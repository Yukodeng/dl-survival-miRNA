from __future__ import annotations
import time
import numpy as np
import pandas as pd
from typing import Dict, Any

from sklearn.model_selection import StratifiedKFold
from sksurv.metrics import integrated_brier_score
from sksurv.linear_model import CoxnetSurvivalAnalysis, CoxPHSurvivalAnalysis
from sksurv.svm import FastKernelSurvivalSVM
from sksurv.ensemble import RandomSurvivalForest, GradientBoostingSurvivalAnalysis

from pss.run_models.common import TunablePipelineBase, ResultsWriterMixin, _model_string, _default_hp_space
from pss.pycox.evaluation.metrics import predictive_deviance  # shared metric (same as deepsurv)
from pss.utils import dataframe_to_scikitsurv_ds


MODEL_MAP = {
    "coxnet": CoxnetSurvivalAnalysis,
    "rsf": RandomSurvivalForest,
    "ssvm": FastKernelSurvivalSVM,
    "sgb": GradientBoostingSurvivalAnalysis
}

# Models whose predict()  already on the Cox log-hazard (linear predictor) scale
# so it can be fed straight into the predictive deviance calculation:
#   - coxnet: predict() = X @ beta (linear predictor)
#   - sgb with loss="coxph": additive ensemble prediction is the log-hazard ratio
# rsf / ssvm produce a monotone risk *ranking* with no hazard scale, so their
# scores are recalibrated onto the log-hazard scale before computing deviance.
_LOG_HAZARD_MODELS = {"coxnet", "sgb"}


class MLSurvivalPipeline(TunablePipelineBase, ResultsWriterMixin):
    """
    ML suvival risk prediction models with built-in hyperparameter tuning (optuna). 

    Args:
        model_type (str): Type (``coxnet``, ``rsf``,  ``ssvm``, ``sgb``)
        sim_type (str): Simulation condition code (e.g., ``BE00Asoo00_TC_linear-moderate``)
        train_df (pd.DataFrame): Training data
        test_df (pd.DataFrame): Testing data
        time_col (str): Default ``time``
        status_col (str): Default ``status``
        batch_col (str): Default ``batch_id``
        hyperparameters (Dict[str), Any] | None = None): Optuna-compatible hyperparameter search space
        storage_url (str): Default ``sqlite:///survmodels-hp-log.db``
        is_stratified (bool): Whether to apply 
    """
    
    def __init__(
        self,
        model_type: str,
        train_df: pd.DataFrame,
        test_df: pd.DataFrame,
        *,
        batchNormType: str | None = None,
        dataName: str | None = None,
        is_stratified: bool = False,
        time_col: str = "time",
        status_col: str = "status",
        batch_col: str = "batch_id",
        hyperparameters: Dict[str, Any] | None = None,
        storage_url: str = "sqlite:///survmodels-hp-log.db",
        today: str | None = None
    ):
        modelString = _model_string(model_type, is_stratified)
        hyperparameters = _default_hp_space(model_type) if hyperparameters is None else hyperparameters
        super().__init__(
            batchNormType=batchNormType,
            dataName=dataName, 
            modelString=modelString,
            hyperparameters=hyperparameters,
            storage_url=storage_url,
            today=today
            )
        self.model_type = model_type
        self.train_df = train_df
        self.test_df = test_df
        self.time_col = time_col
        self.status_col = status_col
        self.batch_col = batch_col
        self.is_stratified = is_stratified
        self._best_params = {}

    # ------------------------------------------------------
    #  helper to conditionally remove/encode batch as features
    # ------------------------------------------------------
    def _with_batch_features(self, df: pd.DataFrame) -> pd.DataFrame:
        if self.batch_col not in df.columns:
            return df
        
        # ----- non-stratified (remove batch id ) ------
        if not self.is_stratified:
            return df.drop(columns=[self.batch_col])
        
        # ---- stratified (one-hot encode batch id) ----
        ## NOTE: implement naive approach of batch stratification by including batch_id as predictor
        return pd.get_dummies(
            df,
            columns=[self.batch_col],
            prefix="batch",
            drop_first=False,
            dtype=float)
        
    # --------------------------------------------------
    #  Optuna objective (k-fold mean validation C-index) 
    # --------------------------------------------------
    def _objective(self, df, n_splits, params, fixed_params=None, **_):
        
        full_params = {**fixed_params, **params} if fixed_params else params
        model = MODEL_MAP[self.model_type](**full_params)
        kf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)

        # stratify by "status_batch" for balanced assignment
        stratify_labels = df[[self.status_col, self.batch_col]].astype(str).agg("_".join, axis=1).values
        
        df = self._with_batch_features(df)
        X, y = dataframe_to_scikitsurv_ds(df, time_col=self.time_col, status_col=self.status_col)

        scores = []
        for train_idx, val_idx in kf.split(df, stratify_labels):
            model.fit(X[train_idx], y[train_idx])
            scores.append(model.score(X[val_idx], y[val_idx]))
            
        return np.mean(scores)
    
    # --------------------------------------------------
    #  Predictive deviance (partial-likelihood based)
    # --------------------------------------------------
    def _risk_is_log_hazard(self, model) -> bool:
        """Whether model.predict() is already on the Cox log-hazard scale."""
        if self.model_type == "coxnet":
            return True
        if self.model_type == "sgb":
            # only the coxph loss returns a log-hazard ratio; other losses
            # (ipcwls / squared) predict on the time scale and are NOT valid here
            return getattr(model, "loss", "coxph") == "coxph"
        return self.model_type in _LOG_HAZARD_MODELS  # rsf / ssvm -> False
 
 
    def _log_risk_scores(self, model, X_tr, X_te, y_tr):
        """Return (log_risk_tr, log_risk_te) on the Cox log-hazard scale.
 
        For coxnet / sgb(coxph) the model's linear predictor is used directly. 
        For rsf / ssvm the raw risk score has no hazard scale, so it is recalibrated 
        with a single univariate Cox fit on the *training* risk and directly applied 
        to the test risk. See notes in the accompanying summary for the caveats.
        """
        risk_tr = np.asarray(model.predict(X_tr), dtype=float).reshape(-1)
        risk_te = np.asarray(model.predict(X_te), dtype=float).reshape(-1)
 
        if self._risk_is_log_hazard(model):
            return risk_tr, risk_te
 
        # --- recalibrate an arbitrary risk ranking onto the log-hazard scale ---
        mu = float(np.mean(risk_tr))
        sd = float(np.std(risk_tr))
        sd = sd if sd > 0 else 1.0
        z_tr = ((risk_tr - mu) / sd).reshape(-1, 1)
        z_te = ((risk_te - mu) / sd).reshape(-1, 1)
 
        cal = CoxPHSurvivalAnalysis()
        cal.fit(z_tr, y_tr)
        slope = float(cal.coef_[0])
        return slope * z_tr.ravel(), slope * z_te.ravel()
 
    def _predictive_deviance(self, model, df_tr, df_te, X_tr, X_te, y_tr):
        """Single train/test predictive deviance (pooled, non-stratified).
 
        Returns (tr_dev, te_dev). Uses the same ``predictive_deviance`` helper as
        the DeepSurv pipeline so the metric definition is identical across models.
        """
        try:
            lr_tr, lr_te = self._log_risk_scores(model, X_tr, X_te, y_tr)
 
            dur_tr = df_tr[self.time_col].to_numpy(dtype=float)
            evt_tr = df_tr[self.status_col].to_numpy(dtype=float)
            dur_te = df_te[self.time_col].to_numpy(dtype=float)
            evt_te = df_te[self.status_col].to_numpy(dtype=float)
 
            # batch_id=None -> pooled (non-stratified) partial-likelihood deviance
            tr_dev = float(predictive_deviance(lr_tr, dur_tr, evt_tr, None))
            te_dev = float(predictive_deviance(lr_te, dur_te, evt_te, None))
        except Exception as e:
            print(f"[WARN] predictive deviance failed for {self.modelString}: {e}")
            tr_dev = te_dev = float("nan")
        return tr_dev, te_dev
    
    # ---------------------------------------------
    # Train/Eval once using self.get_best_params()
    # ---------------------------------------------
    def train(
        self,
        params: Dict[str, Any] | None = None,
        *,
        train_df: pd.DataFrame | None = None,
        test_df: pd.DataFrame | None = None) -> Dict[str, float]:
        
        df_tr = self.train_df.copy() if train_df is None else train_df
        df_te = self.test_df.copy() if test_df is None else test_df
        n_train = df_tr.shape[0]
        
        Xtr, ytr = dataframe_to_scikitsurv_ds(self._with_batch_features(df_tr))
        Xte, yte = dataframe_to_scikitsurv_ds(self._with_batch_features(df_te))

        # =================== Train Model ====================
        params = params or self.get_best_params()
        
        # Hard Override of n_estimators for RSF for large subsets
        if "rsf" in self.modelString and n_train > 5000:
            params["n_estimators"] = 50
            print(f"[INFO] Overriding {self.modelString} n_estimators={params['n_estimators']} for n={n_train}")
                     
        model = MODEL_MAP[self.model_type](**params)
        start = time.time()
        model.fit(Xtr, ytr)
        duration = float(round(time.time() - start, 2))
        
        # ==================== Evaluation ====================
        # C-index ---------------------------
        tr_c = float(model.score(Xtr, ytr))
        te_c = float(model.score(Xte, yte))

        # # IBS -----------------------------
        # try:
        #     tmin = np.ceil(max(ytr[self.time_col].min(), yte[self.time_col].min()))
        #     tmax = np.floor(min(ytr[self.time_col].max(), yte[self.time_col].max()))
        #     times = np.linspace(tmin, tmax, 20)
            
        #     s_tr = np.asarray([[fn(t) for t in times] for fn in model.predict_survival_function(Xtr)])
        #     s_te = np.asarray([[fn(t) for t in times] for fn in model.predict_survival_function(Xte)])
            
        #     tr_brier = float(integrated_brier_score(ytr, ytr, s_tr, times))
        #     te_brier = float(integrated_brier_score(ytr, yte, s_te, times))
        # except Exception:
        #     tr_brier = te_brier = float("nan")
        
        # Predictive deviance ---------------
        # single pooled train/test metric per model (no stratified vs.
        # non-stratified split for the ML models)
        tr_dev, te_dev = self._predictive_deviance(model, df_tr, df_te, Xtr, Xte, ytr)
 
        # stratified/non-stratified counterparts left as NaN (not computed here)
        te_dev_add = np.nan
        te_c_add = np.nan
         
        return (
            duration,
            float(tr_dev), float(te_dev_add), float(te_dev),
            float(tr_c),   float(te_c_add),   float(te_c),
        )
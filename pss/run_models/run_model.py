from __future__ import annotations
from typing import Sequence
import numpy as np
import pandas as pd
import optuna
from ..utils.loading import load_prepared_split

def _make_rows(
    *,
    batchNormType: str,
    data_type: str,
    n_train: int,
    iter_i: int,
    stratified: bool,
    model: str,
    train_cind: float,
    test_cind: float,
    test_cind_add: float,
    train_dev: float,
    test_dev: float,
    test_dev_add: float,
    # train_ibs: float,
    # test_ibs: float
) -> list[dict]:
    batch_type, norm_type = batchNormType.split("_", 1)  # "BE..", "norm.."

    base = dict(
        batch_type=batch_type,
        norm_type=norm_type,
        data_type=str(data_type),
        n_train=int(n_train),
        iter=int(iter_i),
        stratified=bool(stratified),
        model=str(model),
    )
    # --------------------------------------------------------
    # Map primary/additional metrics into fixed output columns.
    # c_ind_ns    = always non-stratified C-index
    # c_ind_s     = always stratified C-index
    # pred_dev_ns = always non-stratified predictive deviance
    # pred_dev_s  = always stratified predictive deviance
    # --------------------------------------------------------
    if stratified:
        test_cind_ns = test_cind_add
        test_cind_s  = test_cind
        test_dev_ns  = test_dev_add
        test_dev_s   = test_dev
    else:
        test_cind_ns = test_cind
        test_cind_s  = test_cind_add
        test_dev_ns  = test_dev
        test_dev_s   = test_dev_add

    base = dict(
        batch_type=batch_type,
        norm_type=norm_type,
        data_type=str(data_type),
        n_train=int(n_train),
        iter=int(iter_i),

        # Indicates training type, not metric type.
        stratified=bool(stratified),
        model=str(model),
    )

    return [
        {
            **base,
            "dataset": "train",
            "cind_s": float(train_cind),
            "cind_ns": float(train_cind),
            "pred_dev_s": float(train_dev),
            "pred_dev_ns": float(train_dev),
            # "ibs": float(train_ibs)
        },
        {
            **base,
            "dataset": "test",
            "cind_s": float(test_cind_s),
            "cind_ns": float(test_cind_ns),
            "pred_dev_s": float(test_dev_s),
            "pred_dev_ns": float(test_dev_ns),
            # "ibs": float(test_ibs)
        }
    ]


def train_over_subsets(
    pipeline,
    *,
    subset_sizes: Sequence[int]=[100,200,500,1000,5000],
    runs_per_size: Sequence[int]=[20,20,20,20,20],
    splits_per_size: Sequence[int]=[3,5,5,5,10],
    trials_per_size: Sequence[int]=[30,30,30,30,30],
    run_seeds: Sequence[int] | None = None, ## update 7/28 (YD): specify seeds for iterations
    trial_threshold: int = 30,
    n_jobs: int = 1,
    is_tune: bool = False,
    is_save: bool = False,
    file_path: str | None = None,
    file_name: str | None = None
    ) -> pd.DataFrame:
    """
    Standalone simulation executer for both MLSurvivalPipeline and DeepSurvPipeline that tunes hyperparameters once per N, then uses the best params for training iterations.

    Args:
        pipeline: an instance of MLSurvivalPipeline or DeepSurvPipeline adapter.
        test_size (int): default ``1000``.
        subset_sizes (List): [100,500,1000,5000,10000].
        runs_per_size (List): [20,20,20,20,20].
        splits_per_size (List): [3,5,5,10,10].
        trials_per_size (List): [30,30,30,30,30].
        run_seeds (List): list of random seeds (int) for the iteration (length should match with the rest List arguments).
        trial_threshold: Number of existing trials in a study to bypass tuning process, default ``30``.
        n_jobs (int): default ``1``.
        is_tune (bool): defualt ``False``.
        is_save (bool) defualt ``False``.
        file_path (str): Folder where the simulaiton results will be saved, default ``None``.
            If ``is_save`` is ``True``, results by default will be saved to `models/<batchNormType>/<dataName>/<modelString>/`
        file_name (str): Name of the reslut file, default ``None``.
            If ``is_save`` is ``True``, results by default will be saved as ``model_results_MMDDYY.csv``
    
    Returns:
        pd.DataFrame: Survival modeling results across conditions.
            Columns:
                Name: 'n train', dtype: int
                Name: 'train time', dtype: float
                Name: 'train C', dtype: float
                Name: 'test C', dtype: float
                Name: 'train predictive deviance', dtype float
                Name: 'test predictiv deviance', dtype: float
            
    Examples
    --------
    """
    model_results = []
    for n, n_runs, n_splits, n_trials in zip(subset_sizes, runs_per_size, splits_per_size, trials_per_size):

        print(f"Running for training size N={n}...")

        # Apply flexible early stopping based on training sample size
        if hasattr(pipeline, "early_stop_per_size"):
            stop_params = pipeline.early_stop_per_size.get(str(n), {})
            pipeline.patience = stop_params.get("patience", 30)
            pipeline.min_delta = stop_params.get("min_delta", 1e-3)

        # ======== Run multiple iterations with custom random seeds ========
        seeds = run_seeds if run_seeds is not None else list(range(n_runs))
        if len(seeds) != n_runs:
            print("Length of run_seeds must match number of runs. Use default seeds.")
            seeds = list(range(n_runs))
        
        run_time, run_train_cind, run_test_cind, run_train_pred_dev, run_test_pred_dev = [],[],[],[],[]
        ## 11/11/2026 allow iteration to take values from run seeds (= seed + 1) instead of starts from 1
        for iter_i in seeds:
            iter_i = iter_i + 1
            train_df, test_df = load_prepared_split(
                pipeline.batchNormType, 
                pipeline.dataName,
                n, iter_i,
                keep_batch=True
            )

            # ================== Tune hyperparameters ====================
            if is_tune:
                _ = pipeline.tune_hyperparameters(
                    train_df, 
                    n_samples=n,
                    n_splits=n_splits,
                    n_trials=n_trials, 
                    trial_threshold=trial_threshold, 
                    n_jobs=n_jobs
                )
            else:
                try:
                    study_name = pipeline._study_name(n)
                    study = optuna.load_study(study_name=study_name, storage=pipeline.storage_url)
                    pipeline._best_params = study.best_params
                    print(f"Found existing Optuna study '{study_name}'. Retrieved hyperparameters: {study.best_params}")
                    
                except Exception:
                    print("No existing Optuna study found. Default hyperparameters will be used.") 
   
            # ============== Train with best hyperparameters =============
            duration, tr_dev, te_dev_add, te_dev, tr_cind, te_cind_add, te_cind = pipeline.train(
                train_df = train_df, 
                test_df = test_df
                )
                            
            # ============== Save evaluation results =============
            # [UPDATE] Add function to directly append to results csv each iteration 
            rows = _make_rows(
                batchNormType = str(pipeline.batchNormType),
                data_type = str(pipeline.dataName),
                n_train = int(n),
                iter_i = int(iter_i),
                stratified = bool(pipeline.is_stratified),
                model = str(pipeline.modelString),
                train_cind = tr_cind,
                test_cind = te_cind,
                test_cind_add = te_cind_add,
                train_dev = tr_dev,
                test_dev = te_dev,
                test_dev_add = te_dev_add
            )
            
            # append to meta results df for returning at the end of the function
            model_results.extend(rows)
            if is_save:
                pipeline.write_rows(rows, file_path=file_path, file_name=file_name, sep="\t", append=True)
            
            run_train_cind.append(tr_cind)
            run_test_cind.append(te_cind)
            run_train_pred_dev.append(tr_dev)
            run_test_pred_dev.append(te_dev)
            run_time.append(duration)
            
            print(f"(runtime: {duration:.2f}s)   |\
                    (C-index)  Train: {tr_cind:.3f}, Test: {te_cind:.3f}   |\
                    (Pred. Dev.)  Train: {tr_dev:.3f}, Test: {te_dev:.3f}\n")  
            
        print(
            f"(Avg. runtime: {np.mean(run_time):.2f}s)   |\
            (C-index)  Train: {round(np.mean(run_train_cind),3)}, Test: {round(np.mean(run_test_cind),3)}   |\
            (Pred. Dev.)  Train: {round(np.nanmean(run_train_pred_dev),3)}, Test: {round(np.nanmean(run_test_pred_dev),3)} (Mean)\n"
        )                
    
    model_results = pd.DataFrame(model_results)

    return model_results

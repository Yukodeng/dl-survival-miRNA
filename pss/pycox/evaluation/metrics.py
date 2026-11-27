from __future__ import annotations
import numpy as np
import pandas as pd

def _validate_inputs(
    duration,
    event,
    risk,
    batch_id=None,
):
    event = np.asarray(event).astype(bool).reshape(-1)
    duration = np.asarray(duration, dtype=float).reshape(-1)
    risk = np.asarray(risk, dtype=float).reshape(-1)

    if not (len(duration) == len(event) == len(risk)):
        raise ValueError("duration, event, and risk must have the same length.")

    if batch_id is not None:
        batch_id = np.asarray(batch_id).reshape(-1)
        if len(batch_id) != len(duration):
            raise ValueError("strata must have the same length as duration, event, and risk.")
    # else:
    #     batch_id = np.zeros(len(duration), dtype=np.int64)
        
    return duration, event, risk, batch_id


def _cindex_one_group(duration: np.ndarray, event: np.ndarray, risk: np.ndarray) -> tuple[float, int]:
    """
    Harrell-style risk-score C-index.

    Higher risk means shorter predicted survival.
    Comparable pairs are defined as:
      i has observed event and duration_i < duration_j.
    """
    concordant = 0.0
    comparable = 0

    for i in range(len(duration)):
        if not event[i]:
            continue

        mask = duration[i] < duration
        n_pairs = int(mask.sum())
        if n_pairs == 0:
            continue

        comparable += n_pairs
        concordant += float(np.sum(risk[i] > risk[mask]))
        concordant += 0.5 * float(np.sum(risk[i] == risk[mask]))

    if comparable == 0:
        return float("nan"), 0

    return float(concordant / comparable), comparable


def concordance_index(
    duration,
    event,
    risk,
    batch_id=None,
    return_pairs: bool = False,
):
    """
    Cox model C-index.

    If strata is supplied, comparisons are restricted within stratum and
    the final C-index is weighted by the number of comparable pairs.
    """
    duration, event, risk, batch_id = _validate_inputs(duration, event, risk, batch_id)

    if batch_id is None:
        score, pairs = _cindex_one_group(duration, event, risk)
        return (score, pairs) if return_pairs else score

    weighted_sum = 0.0
    total_pairs = 0

    for s in np.unique(batch_id):
        idx = batch_id == s
        score_s, pairs_s = _cindex_one_group(duration[idx], event[idx], risk[idx])

        if pairs_s == 0 or np.isnan(score_s):
            continue

        weighted_sum += score_s * pairs_s
        total_pairs += pairs_s

    score = float(weighted_sum / total_pairs) if total_pairs > 0 else float("nan")
    return (score, total_pairs) if return_pairs else score


def partial_log_likelihood_ph(
    log_risk: np.ndarray, 
    duration: np.ndarray, 
    event: np.ndarray,
    mean: bool = True
) -> float:
    """Partial log-likelihood for PH models.
     
    Arguments:
        log_risk {np.array}
            Log partial hazards (e.g. x^T beta).
        duration {np.array}
            Durations.
        event {np.array}
            Events.
        batch_id {np.array or None} (default None)
            Optional batch labels. If provided, risk sets are restricted within each stratum.
        mean {bool} (default: True)
            Return the mean. 
    
    Returns:
        pd.Series or float -- partial log-likelihood or mean.
    """
    
    df = pd.DataFrame(dict(duration=duration, event=event, lph=log_risk))
    pll = (df
           .sort_values('duration', ascending=False)
           .assign(cum_ph=(lambda x: x['lph']
                            .pipe(np.exp)
                            .cumsum()
                            .groupby(x['duration'])
                            .transform('max')))
           .loc[lambda x: x['event'] == 1]
           .assign(pll=lambda x: x['lph'] - np.log(x['cum_ph']))
           ['pll'])
    if mean:
        return pll.mean()
    return pll
    

def stratified_partial_log_likelihood_ph(
    log_risk: np.ndarray,
    duration: np.ndarray,
    event: np.ndarray,
    batch_id: np.ndarray | None = None,
    mean: bool = True,
):
    duration, event, log_risk, batch_id = _validate_inputs(duration, event, log_risk, batch_id)

    if not (
        len(log_risk) == len(duration) == len(event) == len(batch_id)
    ):
        raise ValueError("log_risk, duration, event, and batch_id must have the same length.")

    pll_list = []
    
    for s in np.unique(batch_id):
        idx = batch_id == s

        if np.sum(event[idx]) == 0:
            continue

        pll_s = partial_log_likelihood_ph(
            log_risk=log_risk[idx],
            duration=duration[idx],
            event=event[idx],
            mean=False,
        )

        if len(pll_s) > 0:
            pll_list.append(pll_s)

    if len(pll_list) == 0:
        return float("nan") if mean else pd.Series(dtype=float)

    pll_all = pd.concat(pll_list, ignore_index=True)

    return float(pll_all.mean()) if mean else pll_all


def predictive_deviance(
    log_risk,
    duration,
    event,
    batch_id=None,
):
    if batch_id is None:
        pll_mean = partial_log_likelihood_ph(
            log_risk=log_risk,
            duration=duration,
            event=event,
            mean=True
        )
        
    else:
        pll_mean = stratified_partial_log_likelihood_ph(
            log_risk=log_risk,
            duration=duration,
            event=event,
            batch_id=batch_id,
            mean=True
        )
    return float(-2.0 * pll_mean) if not np.isnan(pll_mean) else float("nan")

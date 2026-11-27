# MOVE TO REPO ROOT TO RUN
import numpy as np
from src.gauge_arbitrage.vf import detector, predict

def params(delta=0.1, c=1.0, s=0.5, L=250, S=1000, refresh=5):
    """
    Parameters:
        c = common noise standard deviation
        s = independent noise standard deviation
        delta = planted drift
        L = estimation window
        S = scored products to take
        refresh = refresh rate for rolling estimation
    """
    return dict(delta=delta, c=c, s=s, L=L, S=S, refresh=refresh)

def simulate(p, T, seed):
    """Two risky log-return columns, shape (T, 2)."""
    rng = np.random.default_rng(seed)
    b = rng.normal(0, p["c"], T)
    e = rng.normal(0, p["s"], (T, 2))
    return b[:, None] + e + p["delta"]*np.array([1, -1])/np.sqrt(2)

def truth(p):
    """Exact (mu, G0, G1) for the two risky assets."""
    c, s, delta = p["c"], p["s"], p["delta"]
    mu = delta*np.array([1, -1])/np.sqrt(2)
    G0 = c**2*np.ones((2, 2)) + s**2*np.eye(2)
    G1 = np.zeros((2, 2))
    return mu, G0, G1

def known_answer(p):
    """Predicted calm direction (cash first) and detector value."""
    mu, G0, G1 = truth(p)
    pred = predict.predict(G0, G1)
    J_star = pred["J"][[2, 0, 1]]
    D_pred = pred["D_pred"] + (pred["J"][:2] @ mu)**2
    return J_star, D_pred

def score(p, R):
    """Compute detector value for a single path of R returns"""
    res = detector.run_detector(R, L=p["L"], refresh=p["refresh"], n_dirs=1, use_cash=True, dt=1.0)
    products = res["products"][p["L"]+1:]
    return products.mean()

def run_paths(p, seeds):
    return np.array([score(p, simulate(p, p["L"]+p["S"]+1, int(s))) for s in seeds])

def compare_to_truth(p, seeds):
    """Compare each path's score and estimated directions with the known answer."""
    J_star, D_pred = known_answer(p)
    scores, direction_agreement = [], []
    for seed in seeds:
        R = simulate(p, p["L"]+p["S"]+1, int(seed))
        res = detector.run_detector(R, L=p["L"], refresh=p["refresh"],
                                    n_dirs=1, use_cash=True, dt=1.0)
        scores.append(res["products"][p["L"]+1:].mean())
        direction_agreement.append(np.abs(res["weights"] @ J_star).mean())

    scores = np.array(scores)
    direction_agreement = np.array(direction_agreement)
    score_gap = scores - D_pred
    gap_mean = score_gap.mean()
    gap_margin = 1.96 * score_gap.std(ddof=1) / np.sqrt(len(seeds))
    return dict(J_star=J_star, D_pred=D_pred, scores=scores,
                direction_agreement=direction_agreement, score_gap=score_gap,
                mean_agreement=direction_agreement.mean(), mean_gap=gap_mean,
                gap_interval=(gap_mean-gap_margin, gap_mean+gap_margin))

def run_experiment(p, ratios, n_paths, seed, alpha=0.05):
    """Calibrate on zero-drift paths, check false positives, and measure power."""
    seed_groups = np.random.SeedSequence(seed).spawn(len(ratios)+1)
    seed_sets = [[int(x.generate_state(1)[0]) for x in group.spawn(n_paths)]
                 for group in seed_groups]

    p_null = {**p, "delta": 0.0}
    null_cal = run_paths(p_null, seed_sets[0])
    cutoff = float(np.quantile(null_cal, 1-alpha))
    null_check = run_paths(p_null, seed_sets[1])

    scores = {0.0: null_check}
    for ratio, seeds in zip(ratios[1:], seed_sets[2:]):
        scores[float(ratio)] = run_paths({**p, "delta": ratio*p["s"]}, seeds)

    counts = np.array([np.sum(scores[float(ratio)] > cutoff) for ratio in ratios])
    power = counts/n_paths
    lower, upper = wilson_interval(power, n_paths)
    return dict(cutoff=cutoff, null_cal=null_cal, scores=scores,
                counts=counts, power=power, lower=lower, upper=upper)

def wilson_interval(p_hat, n, z=1.96):
    """Quantify uncertainty using Wilson interval"""
    center = (p_hat + z*z/(2*n)) / (1 + z*z/n)
    half = z * np.sqrt(p_hat * (1-p_hat)/n + z*z/(4*n*n)) / (1 + z*z/n)
    return center-half, center+half

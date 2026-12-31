"""Recompute the original stratified and sensitivity panels in Extended Data 5 and 9 and Supplementary Figure 6."""

from common import np, ROOT, CACHE, save, meta, h5py
from neighbors import match
from proximity import acceleration, analyze, aggregate
from scipy.stats import pearsonr


def main():
    key = "aging_coronal"
    d = meta(key)
    with h5py.File(ROOT / "aging_coronal.h5ad") as f:
        d["transcripts"] = f["obs/transcript_count"][:]
    z = acceleration(key, d)
    regional = []
    for c, ct in enumerate(d["celltype_levels"]):
        with np.load(CACHE / f"cv_spatial_{c}.npz") as rec:
            for r, region in enumerate(d["subregion_levels"]):
                take = d["subregion"][rec["ix"]] == r
                y = d["age"][rec["ix"][take]]
                if len(y) <= 100:
                    continue
                pred = rec["pred"][take]
                regional.append(
                    dict(
                        cell_type=ct,
                        region=region,
                        cells=len(y),
                        r=pearsonr(y, pred).statistic,
                        mae=np.mean(abs(pred - y)),
                    )
                )
    save("global_by_region", regional)
    by_age = []
    for label, mask in [("young", d["age"] < 16), ("old", d["age"] > 16)]:
        by_age.extend(
            dict(age=label, **x)
            for x in analyze(key, d, z, "main", mask, effectors=["NSC", "T cell"])
        )
    save("age_proximity", by_age)
    out = []
    for variant in ["random", "counts", "by_batch", "raw", "filtered"]:
        alt = d.copy()
        if variant in ("raw", "by_batch", "filtered"):
            pred = np.full(len(z), np.nan)
            for c in range(len(d["celltype_levels"])):
                for p in (
                    ["cv_raw"]
                    if variant == "raw"
                    else ["test_filtered_220"]
                    if variant == "filtered"
                    else ["test_batch_A", "test_batch_B"]
                ):
                    with np.load(CACHE / f"{p}_{c}.npz") as a:
                        pred[a["ix"]] = a["pred"]
            alt["pred"] = pred
            score = acceleration("released", alt)
        else:
            score = z
        if variant not in ("raw", "filtered"):
            match(key, d, variant)
        for group in d["batch_levels"] if variant == "by_batch" else ["both"]:
            mask = None if group == "both" else d["batch"] == list(d["batch_levels"]).index(group)
            result = aggregate(
                analyze(key, d, score, "main" if variant in ("raw", "filtered") else variant, mask)
            )
            out.extend(
                dict(analysis=variant, batch=group, effector=ct, mean_effect=e)
                for ct, e in result.items()
            )
    save("proximity_variations", out)


if __name__ == "__main__":
    main()

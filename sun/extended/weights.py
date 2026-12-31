"""Extract coefficients from verified author model files. No third-party model code is run."""

from pathlib import Path
import pickle, csv, hashlib, subprocess, numpy as np

rev = "2b832f43da5c9426f246178a557d0b688e4b0546"
import json, sys
from urllib.parse import quote

root = Path(sys.argv[1])
expected = json.loads(Path(__file__).with_name("model_hashes.json").read_text())


class ModelFields:
    pass


class Fields(pickle.Unpickler):
    def find_class(self, mod, name):
        if (mod, name) in [
            ("sklearn.pipeline", "Pipeline"),
            ("sklearn.preprocessing._data", "StandardScaler"),
            ("sklearn.linear_model._coordinate_descent", "LassoCV"),
        ]:
            return ModelFields
        return {
            ("numpy", "dtype"): np.dtype,
            ("numpy.core.numeric", "_frombuffer"): np._core.numeric._frombuffer,
            ("numpy.core.multiarray", "scalar"): np._core.multiarray.scalar,
        }[mod, name]


def get(name):
    p = root / "models" / name
    p.parent.mkdir(parents=True, exist_ok=True)
    if not p.exists():
        url = (
            "https://raw.githubusercontent.com/sunericd/SpatialAgingClock/"
            + rev
            + "/spatialclock/clocks/"
            + ("mean_impute_files/" if name.endswith(".csv") else "")
            + "lasso_cv5_nalphas20_spatialsmooth_alpha08_neigh20_"
            + quote(name)
        )
        subprocess.run(["curl", "-fsSL", url, "-o", str(p)], check=True)
    b = p.read_bytes()
    if hashlib.sha1(("blob %d\0" % len(b)).encode() + b).hexdigest() != expected[name]:
        raise ValueError(name)
    return p


for name in expected:
    if name.endswith(".csv"):
        continue
    ct = name[:-4]
    with get(name).open("rb") as f:
        (_, sc), (_, reg) = Fields(f).load().steps
    with get(ct + ".csv").open() as f:
        g, values = list(csv.reader(f))
    assert np.allclose(sc.mean_, np.array(values, float)) and len(g) == 300
    np.savez(
        root / "models" / (ct + ".npz"),
        genes=g,
        mean=sc.mean_,
        scale=sc.scale_,
        coef=reg.coef_,
        intercept=reg.intercept_,
        alpha=reg.alpha_,
    )
    print(ct, len(g), reg.alpha_)

import glob, json, csv, os, re
import numpy as np

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
WORKDIR = os.environ.get("XFER_WORK", os.path.join(ROOT, "_xfer", "work"))
_W = WORKDIR
_B = os.environ["BENCH"]
TERMS = ["fa_elec","fa_dun","hbond_sr_bb","hbond_lr_bb","hbond_bb_sc","hbond_sc","fa_atr",
         "fa_rep","fa_sol","rama_prepro","p_aa_pp","fa_intra_sol","yhh_planarity",
         "fa_intra_rep","lk_ball_wtd","pro_close","dslf_fa13","omega"]
FEAT = ["Ab_" + t for t in TERMS] + ["Ag_" + t for t in TERMS]
_feat = {}
for _f in glob.glob(os.path.join(_W, "feat", "shard_*.json")):
    _feat.update(json.load(open(_f))["data"])
def _conf(pred, mod, tgt, model):
    t = {"vhh": "nanobody", "vhvl": "antibody"}[mod]
    try:
        if pred == "Chai-1":
            d = np.load(os.path.join(_B, "Chai-1", t, "bound", tgt,
                                     "scores.model_idx_%s.npz" % model.split("_")[-1]))
            return float(d["iptm"].ravel()[0])
        if pred == "Boltz-1":
            return float(json.load(open(os.path.join(_B, "Boltz-1", t, "bound",
                   "confidence_%s_model_%s.json" % (tgt, model.split("_")[-1]))))["iptm"])
        m = re.search(r"fold_(.+)_seed(\d+)_model_(\d+)$", model)
        return float(json.load(open(os.path.join(_B, "AF3", t, "bound",
               "fold_%s_seed%s_summary_confidences_%s.json" % m.groups())))["iptm"])
    except Exception:
        return None
ROWS = []
for _r in csv.DictReader(open(os.path.join(_W, "dockq.csv"))):
    _k = "%s|%s|%s|%s" % (_r["predictor"], _r["modality"], _r["target"], _r["model"])
    if _k not in _feat: continue
    _rec = _feat[_k]
    if _rec.get("Ab_n", 0) == 0 or _rec.get("Ag_n", 0) == 0: continue
    _d, _i = float(_r["dockq"]), float(_r["irmsd"])
    _lab = 1 if (_d > 0.49 and _i < 2.0) else (0 if (_d <= 0.40 and _i >= 2.0) else None)
    if _lab is None: continue
    ROWS.append(dict(pred=_r["predictor"], mod=_r["modality"], tgt=_r["target"], y=_lab,
                     x=[_rec[c] for c in FEAT],
                     iptm=_conf(_r["predictor"], _r["modality"], _r["target"], _r["model"])))

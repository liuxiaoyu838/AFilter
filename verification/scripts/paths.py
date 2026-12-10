"""Where everything lives, for every verification script.

Set AFILTER_VERIFY_ROOT to the directory holding the extracted archives; it defaults to
~/AFilter. The layout under it is _raw/zip1, _raw/zip2, _verify/results, _verify/work.
"""
import os
BASE = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
RAW  = os.path.join(BASE, "_raw")
Z1   = os.path.join(RAW, "zip1", "original final code")
Z2   = os.path.join(RAW, "zip2", "AFilter_final_code&data_2")
LAST = os.path.join(Z1, "last version")
PREV = os.path.join(Z1, "second-to-last version")
RES  = os.path.join(BASE, "_verify", "results")
WORK = os.path.join(BASE, "_verify", "work")
MATRIX = {m: os.path.join(LAST, f"no_relax_{m}_interface_energies_5.csv") for m in ("vhh","vhvl")}
CHECKED = {m: os.path.join(LAST, f"{m}_checked") for m in ("vhh","vhvl")}
VALID  = {m: os.path.join(LAST, "19_valid", f"New_{m}_valid_set.csv") for m in ("vhh","vhvl")}
EVALLOG= {m: os.path.join(LAST, "19_valid", f"{m}_RF_models.csv") for m in ("vhh","vhvl")}
TERMS = ["fa_elec","fa_dun","hbond_sr_bb","hbond_lr_bb","hbond_bb_sc","hbond_sc","fa_atr","fa_rep",
         "fa_sol","rama_prepro","p_aa_pp","fa_intra_sol","yhh_planarity","fa_intra_rep",
         "lk_ball_wtd","pro_close","dslf_fa13","omega"]
os.makedirs(RES, exist_ok=True); os.makedirs(WORK, exist_ok=True)

def save(name, obj):
    import json
    p=os.path.join(RES, name)
    with open(p,"w") as f: json.dump(obj,f,indent=1,default=str)
    print("wrote", p)

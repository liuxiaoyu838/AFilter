"""Is KNN's top AUC learning, or nearest-neighbour retrieval of sibling conformations?

Each PDB entry contributes many AF3 conformations. Under the published conformation-level
split, a validation row's nearest neighbour can be another conformation of the SAME complex.
An instance-based learner then retrieves a near-duplicate instead of generalising an energy
rule. Test: (1) how often is the nearest training neighbour a same-PDB sibling, and
(2) what happens to each algorithm's AUC when the split is grouped by PDB entry.
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
import numpy as np
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier, AdaBoostClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.neighbors import KNeighborsClassifier, NearestNeighbors
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupShuffleSplit, train_test_split
from sklearn.metrics import roc_auc_score
from paths import MATRIX, save

OUTER = 10

def load(m):
    with open(MATRIX[m]) as fh: rows = [r for r in csv.DictReader(fh)]
    feats = [c for c in rows[0] if c.startswith(f"{m}_Ab_") or c.startswith(f"{m}_Ag_")]
    X = np.array([[float(r[c]) for c in feats] for r in rows])
    y = np.array([int(r["output"]) for r in rows])
    pdb = np.array([r["pdb_id"].split("_")[0] for r in rows])
    return X, y, pdb

def algos(seed):
    return {
        "KNN":           KNeighborsClassifier(n_neighbors=5),
        "RandomForest":  RandomForestClassifier(n_estimators=100, max_depth=5, random_state=seed),
        "GBDT":          GradientBoostingClassifier(random_state=seed),
        "AdaBoost":      AdaBoostClassifier(random_state=seed),
        "Decision Tree": DecisionTreeClassifier(random_state=seed),
        "Naive Bayes":   GaussianNB(),
    }

out = {}
for m in ("vhh", "vhvl"):
    X, y, pdb = load(m)
    res = {"conformation_split": {}, "pdb_grouped_split": {}}
    nn_same_pdb = []

    for o in range(OUTER):
        splits = {}
        tr, te = train_test_split(np.arange(len(y)), test_size=.2, random_state=o, stratify=y)
        splits["conformation_split"] = (tr, te)
        gss = GroupShuffleSplit(n_splits=1, test_size=.2, random_state=o)
        splits["pdb_grouped_split"] = next(gss.split(X, y, groups=pdb))

        for name, (tr, te) in splits.items():
            sc = StandardScaler().fit(X[tr])
            Xtr, Xte = sc.transform(X[tr]), sc.transform(X[te])
            if name == "conformation_split":
                _, idx = NearestNeighbors(n_neighbors=1).fit(Xtr).kneighbors(Xte)
                nn_same_pdb.append(float(np.mean(pdb[tr][idx[:, 0]] == pdb[te])))
            for a, clf in algos(o).items():
                Z = (Xtr, Xte) if a in ("KNN", "Naive Bayes") else (X[tr], X[te])
                clf.fit(Z[0], y[tr])
                res[name].setdefault(a, []).append(
                    float(roc_auc_score(y[te], clf.predict_proba(Z[1])[:, 1])))

    out[m] = {
        "n_rows": int(len(y)), "n_pdb_entries": int(len(set(pdb))),
        "rows_per_entry_median": float(np.median(np.unique(pdb, return_counts=True)[1])),
        "nearest_train_neighbour_is_same_pdb": round(float(np.mean(nn_same_pdb)), 4),
        "auc": {s: {a: dict(mean=round(float(np.mean(v)), 4), sd=round(float(np.std(v)), 4))
                    for a, v in d.items()} for s, d in res.items()},
    }
    for s in res:
        rank = sorted(res[s], key=lambda a: -np.mean(res[s][a]))
        out[m]["auc"][s]["_rank"] = rank
        out[m]["auc"][s]["_knn_rank"] = rank.index("KNN") + 1

print(json.dumps(out, indent=1))
save("v46_knn.json", out)

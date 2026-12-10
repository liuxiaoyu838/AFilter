import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import shutil

old_path = ROOT + '/old_pdb_data/dvi/vhvl_rcsb'
new_path = ROOT + '/new_pdb_data/vhvl/2'
non_redundant_list = open('SAbDab_max95_non_redundant.csv', mode='r').readlines()

old_list = os.listdir(old_path)

for i in old_list:
    for j in non_redundant_list:
        if i[0:4] == j.split(',')[0] and float(j.split(',')[1]) < 2.8:
            shutil.copy(old_path+'/'+i, new_path)

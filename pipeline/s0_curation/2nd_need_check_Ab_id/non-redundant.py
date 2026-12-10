import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import shutil


# old_path = ROOT + '/old_pdb_data/dvi/vhvl_rcsb'
# new_path = ROOT + '/new_pdb_data/vhvl/2'

sabdab_list = open('sabdab_summary_all.csv', mode='r').readlines()
non_redundant_list = open('SAbDab_max95_non_redundant.csv', mode='r').readlines()

new = open('new_sabdab.csv', mode='w+', buffering=1)

for i in non_redundant_list:
    for j in sabdab_list:
        try:
            if i.split(',')[0] == j.split(',')[0] and float(i.split(',')[1]) < 2.8:
                new.write(j)
        except:
            continue

# old_list = os.listdir(old_path)
#
# for i in old_list:
#     for j in non_redundant_list:
#         if i[0:4] == j.split(',')[0] and float(j.split(',')[1]) < 2.8:
#             shutil.copy(old_path+'/'+i, new_path)

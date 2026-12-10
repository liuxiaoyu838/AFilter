import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import shutil
import re


sab_list = open('rcsb_true_2.csv', mode='r').readlines()
rcsb_vhh_list = os.listdir(ROOT + '/new_pdb_data/2nd_need_check_Ab_id/RCSB_AF3_vhh')
rcsb_vhvl_list = os.listdir(ROOT + '/new_pdb_data/2nd_need_check_Ab_id/RCSB_AF3_vhvl')

for i in sab_list:
    notok = 0
    try:
        if i.split(',')[2] == 'NA':
            for j in rcsb_vhh_list:
                if i.split(',')[0] in j:
                    notok = 1
            if notok == 0:
                shutil.copy(ROOT + '/new_pdb_data/2nd_need_check_Ab_id/all_structures/raw/'+i.split(',')[0]+'.pdb', ROOT + '/new_pdb_data/2nd_need_check_Ab_id/SAbDab_vhh')
        if i.split(',')[2] != 'NA':
            for k in rcsb_vhvl_list:
                if i.split(',')[0] in k:
                    notok = 2
            if notok == 0:
                shutil.copy(ROOT + '/new_pdb_data/2nd_need_check_Ab_id/all_structures/raw/'+i.split(',')[0]+'.pdb', ROOT + '/new_pdb_data/2nd_need_check_Ab_id/SAbDab_vhvl')
    except:
        continue
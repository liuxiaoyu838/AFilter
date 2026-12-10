import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
#!/usr/bin/env python

import os
import shutil

check_path = ROOT + '/new_pdb_data/final_check/SAbDab_vhvl/'
check_list = os.listdir(check_path)
error_log = open('1.csv', mode='w+', buffering=1)

for i in check_list:
    try:
        chain_id = open(check_path+'/'+i+'/'+'Ab_chain.txt', mode='r').readlines()[0]
        if chain_id != 'AB':
            error_log.write(str(i)+'\n')
    except:
        print(str(i))
        continue
error_log.close()
import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import sys
import pandas as pd
import shutil


delect_path = ROOT + '/4_checked/final_dataset/SAbDab_vhvl'
delect_list = os.listdir(delect_path)

log_list = open('SAbDab_vhvl_log.csv', mode='r').readlines()

for i in log_list:
    for j in delect_list:
        if i.replace('\n', '')==j:
            try:
                shutil.rmtree(delect_path+'/'+j)
            except:
                continue
import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import subprocess
import shutil
import pandas as pd
import json

json_path = ROOT + '/6_dockq/' + 'vhvl_json'
file = open(ROOT + '/6_dockq/' + 'vhvl_dockq_score', 'w+', buffering=1)

json_file_list = os.listdir(json_path)

for i in json_file_list:
    try:
        d = json.load(open(json_path + '/' + i, 'r'))

        DockQ_score = 0
        F1_score = 0
        iRMSD_score = 0
        LRMSD_score = 0
        count = 0

        for k in d['best_result'].keys():

            if 'A' in k and 'B' not in k:
                count = count + 1
                DockQ_score = DockQ_score + d['best_result'][k]['DockQ']
                F1_score = F1_score + d['best_result'][k]['F1']
                iRMSD_score = iRMSD_score + d['best_result'][k]['iRMSD']
                LRMSD_score = LRMSD_score + d['best_result'][k]['LRMSD']

            if 'B' in k and 'A' not in k:
                count = count + 1
                DockQ_score = DockQ_score + d['best_result'][k]['DockQ']
                F1_score = F1_score + d['best_result'][k]['F1']
                iRMSD_score = iRMSD_score + d['best_result'][k]['iRMSD']
                LRMSD_score = LRMSD_score + d['best_result'][k]['LRMSD']

        DockQ_avg_score = DockQ_score / count
        F1_avg_score = F1_score / count
        iRMSD_avg_score = iRMSD_score / count
        LRMSD_avg_score = LRMSD_score / count

        file.write(i+';'+'DockQ'+';'+str(DockQ_avg_score)+   ';'   +'F1'+';'+str(F1_avg_score)+   ';'   +'iRMSD'+';'+str(iRMSD_avg_score)+   ';'   +'LRMSD'+';'+str(LRMSD_avg_score)+'\n')
    except:
        print(str(i))
        continue

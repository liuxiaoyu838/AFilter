import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import subprocess
import shutil
import pandas as pd

name = 'vhvl_checked'
name2 = 'vhvl_json'

path = ROOT + '/6_dockq/' + name
path2 = ROOT + '/6_dockq/' + name2

file = open(ROOT + '/6_dockq/' + name + '_dockq', 'w+', buffering=1)
filelist = os.listdir(path)
filelist2 = os.listdir(path)

for i in filelist:
    try:
        if 'rcsb' not in i:
            pdb1 = path + '/' + i
            for j in filelist2:
                if 'rcsb' in j and i[:4] == j[:4]:
                    pdb2 = path + '/' + j

                    process = subprocess.Popen(['DockQ', pdb1, pdb2, '--mapping', 'AB*:AB*', '--json', f'{path2}/{str(i[:-4])}.json'], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                    stdout, stderr = process.communicate()

                    with open(f'{path2}/' + str(i[:-4]) + '.json', 'r') as file1:
                        lines = file1.readlines()

                    values = []
                    for line in lines:
                        if '"best_dockq":' in line:
                            value = line.split('"best_dockq":')[1].strip()[:10]
                        if '"GlobalDockQ":' in line:
                            value2 = line.split('"GlobalDockQ":')[1].strip()[:10]

                    file.write(str(i[:-4]) + ';' + 'best_dockq' + ';' +  str(value) + ';' + 'GlobalDockQ' + ';' + str(value2) + '\n')
    except:
        continue
file.close()

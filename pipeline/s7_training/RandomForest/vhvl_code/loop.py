import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import subprocess
import shutil
import os

main_path = ROOT + '/18_training/RandomForest/vhvl'

for i in range(1000):
    os.makedirs(main_path + '/' + str(i))
    shutil.copy(main_path + '/files/RandomForest.py', main_path + '/' + str(i))
    shutil.copy(main_path + '/files/New_vhvl_train_set.csv', main_path + '/' + str(i))
    subprocess.run(['python', main_path + '/' + str(i) + '/' + 'RandomForest.py'], cwd=main_path + '/' + str(i))

import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import subprocess
import shutil
import os

input_path = ROOT + '/1_vhvl_rcsb_recl'
output_path = ROOT + '/2_vhvl_rcsb_pdbfix'

input_list = os.listdir(input_path)

for i in input_list:
    subprocess.run(['pdbfixer', input_path+'/'+i, '--output='+output_path+'/'+i])
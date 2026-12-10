import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import subprocess
import shutil
import os

input_path = ROOT + '/new_pdb_data/vhvl/2_remove_h'
output_path = ROOT + '/new_pdb_data/vhvl/2_pdbfixer'

input_list = os.listdir(input_path)

for i in input_list:
    subprocess.run(['pdbfixer', input_path+'/'+i, '--output='+output_path+'/'+i])

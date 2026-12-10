import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import pymol
from pymol import cmd ##导入相应的包
# 初始化 PyMOL
# pymol.finish_launching()

input_path = ROOT + '/new_pdb_data/vhvl/2_rcsb'
output_path = ROOT + '/new_pdb_data/vhvl/2_remove_h'

pdblist = os.listdir(input_path)

for i in pdblist:
    cmd.load(input_path+'/'+i)
    cmd.remove('hydrogens')
    cmd.save(output_path+'/'+i)
    cmd.delete('all')

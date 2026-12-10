import os
import pymol
from pymol import cmd ##导入相应的包
# 初始化 PyMOL
# pymol.finish_launching()

input_path = 'vhvl_checked'
output_path = 'vhvl_remove'

pdblist = os.listdir(input_path)

for i in pdblist:
    cmd.load(input_path+'/'+i)
    cmd.remove('hydrogens')
    cmd.save(output_path+'/'+i)
    cmd.delete('all')

import os
import shutil
from Bio.PDB import *
from pyrosetta import *
from pyrosetta import init
from pyrosetta.toolbox import *
from pyrosetta.rosetta.core.pose import renumber_pdbinfo_based_on_conf_chains
init()

mian_path = 'vhvl_remove'
new_path = 'vhvl_checked'
trans_path = 'trans'
filelist = os.listdir(mian_path)

for i in filelist:
    shutil.copy(mian_path + '/' + i, trans_path)
    try:

        pose = pyrosetta.pose_from_pdb(trans_path + '/' + i)

        pose.dump_pdb(new_path + '/' + i)
        os.remove(trans_path + '/' + i)
    except:
        print('===========================================================')

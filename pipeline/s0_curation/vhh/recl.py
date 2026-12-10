import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import shutil
from Bio.PDB import *
from pyrosetta import *
from pyrosetta import init
from pyrosetta.toolbox import *
from pyrosetta.rosetta.core.pose import renumber_pdbinfo_based_on_conf_chains
init()

mian_path = ROOT + '/new_pdb_data/vhh/4-2'
new_path = ROOT + '/new_pdb_data/vhh/5'
trans_path = ROOT + '/new_pdb_data/vhh/trans'
filelist = os.listdir(mian_path)

for i in filelist:
    shutil.copy(mian_path + '/' + i, trans_path)
    try:
        cleanATOM(trans_path + '/' + i, trans_path + '/' + i)
        pose = pyrosetta.pose_from_pdb(trans_path + '/' + i)
        renumber_pdbinfo_based_on_conf_chains(pose)
        pose.dump_pdb(new_path + '/' + i)
        os.remove(trans_path + '/' + i)
    except:
        print('===========================================================')

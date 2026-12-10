import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import sys
from pdb2sql import pdb2sql
from pdb2sql import interface
from Bio.PDB import *
import numpy as np
# import torch  # unused in this script; see docs/release_notes.md
# import dgl  # unused in this script; see docs/release_notes.md
import matplotlib.pyplot as plt
# import networkx as nx  # unused in this script; see docs/release_notes.md
import shutil
from itertools import *
import pandas as pd
import random
import numpy as np
from pyrosetta import *
from pyrosetta import init, Pose
from pyrosetta.rosetta.core.scoring import *
# from copy.ddg import relaxPose
init()
from pyrosetta import *
from pyrosetta.rosetta.core.pose import get_chain_id_from_chain
from pyrosetta.rosetta.core.pose import append_pose_to_pose
from pyrosetta.rosetta.core.pose import renumber_pdbinfo_based_on_conf_chains
from pyrosetta.rosetta import *
from pyrosetta.toolbox import *
from pyrosetta.teaching import *
init("-ignore_unrecognized_res 1 -ex1 -ex2 -flip_HNQ -relax:cartesian -nstruct 200 -crystal_refine -optimization:default_max_cycles 200")
sfxn = pyrosetta.rosetta.core.scoring.ScoreFunction()

pdblist = pd.read_csv('rcsb_true_2.csv', sep = ',', header = 0)

for i in range(len(pdblist['pdb'])):

    a = str(pdblist['pdb'][i])
    b = str(pdblist['Hchain'][i])
    c = str(pdblist['Lchain'][i])
    d = str(pdblist['antigen_chain'][i]).replace('|','').replace(' ','')

    filelist = os.listdir(ROOT + '/new_pdb_data/3rd/SAbDab_vhvl')

    for j in filelist:
        if a == j[:-4]:

            shutil.copy(ROOT + '/new_pdb_data/3rd/SAbDab_vhvl/' + j, ROOT + '/new_pdb_data/3rd/trans')
            cleanATOM(ROOT + '/new_pdb_data/3rd/trans/'+j, ROOT + '/new_pdb_data/3rd/trans/'+j)
            testPose = Pose()

            try:
                testPose = pyrosetta.pose_from_pdb(ROOT + '/new_pdb_data/3rd/trans/'+j)

                combine_pose = Pose()

                H_res_count = int(0)
                L_res_count = int(0)
                A_res_count = int(0)

                orderH = get_chain_id_from_chain(b, testPose)
                chainH_pose = testPose.split_by_chain()[orderH]

                combine_pose.assign(chainH_pose)

                if c != 'nan':
                    orderL = get_chain_id_from_chain(c, testPose)
                    chainL_pose = testPose.split_by_chain()[orderL]

                    chainH_pose_last_residue = combine_pose.total_residue()
                    combine_pose.append_pose_by_jump(chainL_pose, jump_anchor_residue=chainH_pose_last_residue)
                    combine_pose.update_residue_neighbors()
                    combine_pose.update_pose_chains_from_pdb_chains()
                    combine_pose.conformation().detect_disulfides()

                for y in range(len(d)):

                    order_i_0 = get_chain_id_from_chain(d[y], testPose)
                    sub_pose_i_0 = testPose.split_by_chain()[order_i_0]

                    chain_pose_last_residue = combine_pose.total_residue()
                    combine_pose.append_pose_by_jump(sub_pose_i_0, jump_anchor_residue=chain_pose_last_residue)
                    combine_pose.update_residue_neighbors()
                    combine_pose.update_pose_chains_from_pdb_chains()
                    combine_pose.conformation().detect_disulfides()

                combine_pose.dump_pdb(ROOT + '/new_pdb_data/3rd/trans/'+j)
                cleanATOM(ROOT + '/new_pdb_data/3rd/trans/'+j, ROOT + '/new_pdb_data/3rd/trans/'+j)
                combine_pose2 = pyrosetta.pose_from_pdb(ROOT + '/new_pdb_data/3rd/trans/'+j)
                renumber_pdbinfo_based_on_conf_chains(combine_pose2)

                H_res_count = H_res_count + (int(combine_pose.chain_end(get_chain_id_from_chain(b, combine_pose))) - int(combine_pose.chain_begin(get_chain_id_from_chain(b, combine_pose))) + int(1))
                L_res_count = L_res_count + (int(combine_pose.chain_end(get_chain_id_from_chain(c, combine_pose))) - int(combine_pose.chain_begin(get_chain_id_from_chain(c, combine_pose))) + int(1))
                A_res_count = A_res_count + int(combine_pose.total_residue())

                name = ROOT + '/new_pdb_data/3rd/recl_seq_vhvl/' + a + '_' + 'Abseq1-' + str(H_res_count + L_res_count) + '---' + 'Agseq' + str(H_res_count + L_res_count+int(1)) + '-' + str(A_res_count) + '_SAbDab_' + str(random.randint(0, 10000)) + '.pdb'
                combine_pose2.dump_pdb(name)
            except:
                continue

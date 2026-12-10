import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
#!/usr/bin/env python
import os
from pdb2sql import pdb2sql
from pdb2sql import interface

import os
import shutil
from Bio import Align
from Bio.Seq import Seq
from Bio.PDB import *
import pyrosetta
from pyrosetta import *
from pyrosetta import init, Pose
from pyrosetta.teaching import *
from pyrosetta.rosetta.core.scoring import *
from pyrosetta.rosetta import *
from pyrosetta.toolbox import *
# from pyrosetta.rosetta.core.scoring.sc import ShapeComplementarityCalculator
from pyrosetta.rosetta.core.pose import renumber_pdbinfo_based_on_conf_chains, get_chain_id_from_chain
from pyrosetta.rosetta.core.conformation import ResidueFactory
from pyrosetta.rosetta.core.chemical import PatchOperation
from pyrosetta.rosetta.core.chemical import ChemicalManager
from pyrosetta.rosetta.numeric import xyzVector_double_t
from pyrosetta.rosetta.core.id import NamedAtomID
init()

chain_seq = 'AC'

pdb_path = ROOT + '/new_pdb_data/vhh/1-2-1'
new_path = ROOT + '/new_pdb_data/vhh/1-2-2'
pdb_list = os.listdir(pdb_path)

for i in pdb_list:
    pose = pyrosetta.pose_from_pdb(pdb_path + '/' + i)
    re_chain_pose = Pose()

    for x in range(len(chain_seq)):

        order = get_chain_id_from_chain(chain_seq[x], pose)
        sub_pose = pose.split_by_chain()[order]

        chain_pose_last_residue = re_chain_pose.total_residue()
        if int(chain_pose_last_residue) == 0:
            re_chain_pose.assign(sub_pose)
        if int(chain_pose_last_residue) != 0:
            re_chain_pose.append_pose_by_jump(sub_pose, jump_anchor_residue=chain_pose_last_residue)
            re_chain_pose.update_residue_neighbors()
            re_chain_pose.update_pose_chains_from_pdb_chains()
            re_chain_pose.conformation().detect_disulfides()

    re_chain_pose.dump_pdb(new_path + '/' + i)


#
# ss2 = pose.sequence()
#
# # Define sequences
# seq1 = Seq("TGTGACTA")
# seq2 = Seq("CATGGTCA")
#
# # Initialize the aligner
# aligner = Align.PairwiseAligner()
#
# # Display aligner properties
# print(aligner)
#
# # Perform alignment
# alignments = aligner.align(seq1, seq2)
#
# # Display results
# for alignment in alignments:
#     print(alignment)

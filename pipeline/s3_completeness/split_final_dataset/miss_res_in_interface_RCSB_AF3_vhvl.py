import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
#!/usr/bin/env python

import os
import shutil

import os
from pdb2sql import pdb2sql
from pdb2sql import interface
import math

import os
import shutil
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
# from pyrosetta.rosetta.core.id import NamedAtomID
init()

import re

log = open('RCSB_AF3_vhvl_log.csv', mode='w+', buffering=1)
check_path = ROOT + '/7_energies/RCSB_AF3_vhvl'
check_list = os.listdir(check_path)

for i in check_list:

    pose = pyrosetta.pose_from_pdb(check_path + '/' + i + '/' + i + '.pdb')

    distance1 = 0
    distance2 = 0
    distance3 = 0
    distance4 = 0

    Ab_res_list = open(check_path + '/' + i + '/' + 'Ab_inter_res.csv', mode='r').readlines()[0].split('], [')

    for j in Ab_res_list:

        try:
            A = ''.join(re.findall(r'[a-zA-Z]', j))
            B = ''.join(re.findall(r'\d', j))
            c1 = pose.residue(pose.pdb_info().pdb2pose(chain=A, res=(int(B) + 0))).xyz("CA")
            c0 = pose.residue(pose.pdb_info().pdb2pose(chain=A, res=(int(B) - 1))).xyz("CA")
            c2 = pose.residue(pose.pdb_info().pdb2pose(chain=A, res=(int(B) + 1))).xyz("CA")
            distance1 = math.sqrt((c0[0] - c1[0]) ** 2 + (c0[1] - c1[1]) ** 2 + (c0[2] - c1[2]) ** 2)
            distance2 = math.sqrt((c2[0] - c1[0]) ** 2 + (c2[1] - c1[1]) ** 2 + (c2[2] - c1[2]) ** 2)

            if distance1 > 4.5 or distance2 > 4.5:
                log.write(str(i) + '\n')
        except:
            continue

    Ag_res_list = open(check_path + '/' + i + '/' + 'Ag_inter_res.csv', mode='r').readlines()[0].split('], [')

    for k in Ag_res_list:

        try:
            D = ''.join(re.findall(r'[a-zA-Z]', k))
            E = ''.join(re.findall(r'\d', k))
            f1 = pose.residue(pose.pdb_info().pdb2pose(chain=D, res=(int(E) + 0))).xyz("CA")
            f0 = pose.residue(pose.pdb_info().pdb2pose(chain=D, res=(int(E) - 1))).xyz("CA")
            f2 = pose.residue(pose.pdb_info().pdb2pose(chain=D, res=(int(E) + 1))).xyz("CA")
            distance3 = math.sqrt((f0[0] - f1[0]) ** 2 + (f0[1] - f1[1]) ** 2 + (f0[2] - f1[2]) ** 2)
            distance4 = math.sqrt((f2[0] - f1[0]) ** 2 + (f2[1] - f1[1]) ** 2 + (f2[2] - f1[2]) ** 2)

            if distance3 > 4.5 or distance4 > 4.5:
                log.write(str(i) + '\n')
        except:
            continue
log.close()
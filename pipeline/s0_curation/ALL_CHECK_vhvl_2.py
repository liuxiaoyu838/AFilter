import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
#!/usr/bin/env python

import os
import shutil
import random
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

antibody_format = 'vhvl'
NO_id = '2'

check_path = ROOT + '/new_pdb_data/'+antibody_format+'/'+NO_id
check_list = os.listdir(check_path)
destination_path = ROOT + '/new_pdb_data/'+antibody_format+'/'+NO_id+'_destination'

trans_path = ROOT + '/new_pdb_data/'+antibody_format+'/trans'
failed_log = open(ROOT + '/new_pdb_data/'+antibody_format+'/'+antibody_format+'_'+NO_id+'_failed_log.csv', mode='w+', buffering=1)

for i in check_list:

    try:
        if 'rcsb' in i:

            i_H_res_count = int(0)
            i_L_res_count = int(0)
            i_A_res_count = int(0)

            cleanATOM(check_path + '/' + i, trans_path + '/' + i)

            pose_i_0 = pyrosetta.pose_from_pdb(trans_path + '/' + i)
            renumber_pdbinfo_based_on_conf_chains(pose_i_0)
            chain_res_i_0 = pose_i_0.pdb_info().short_desc().replace(':','')
            chain_list_i_0 = chain_res_i_0.split(' ')
            chain_id_i_0 = []

            for p_0_0 in chain_list_i_0:
                chain_id_i_0.append(p_0_0[0])

            chain_txt_i_0 = ''
            for p_0 in chain_id_i_0:
                chain_txt_i_0 = chain_txt_i_0 + p_0

            re_chain_pose_i_0 = Pose()
            for y in range(len(chain_txt_i_0)):

                order_i_0 = get_chain_id_from_chain(chain_txt_i_0[y], pose_i_0)
                sub_pose_i_0 = pose_i_0.split_by_chain()[order_i_0]

                chain_pose_last_residue = re_chain_pose_i_0.total_residue()
                if int(chain_pose_last_residue) == 0:
                    re_chain_pose_i_0.assign(sub_pose_i_0)
                if int(chain_pose_last_residue) != 0:
                    re_chain_pose_i_0.append_pose_by_jump(sub_pose_i_0, jump_anchor_residue=chain_pose_last_residue)
                    re_chain_pose_i_0.update_residue_neighbors()
                    re_chain_pose_i_0.update_pose_chains_from_pdb_chains()
                    re_chain_pose_i_0.conformation().detect_disulfides()

            renumber_pdbinfo_based_on_conf_chains(re_chain_pose_i_0)

            i_H_res_count = i_H_res_count + (int(re_chain_pose_i_0.chain_end(get_chain_id_from_chain('A', re_chain_pose_i_0))) - int(
                re_chain_pose_i_0.chain_begin(get_chain_id_from_chain('A', re_chain_pose_i_0))) + int(1))
            i_L_res_count = i_L_res_count + (int(re_chain_pose_i_0.chain_end(get_chain_id_from_chain('B', re_chain_pose_i_0))) - int(
                re_chain_pose_i_0.chain_begin(get_chain_id_from_chain('B', re_chain_pose_i_0))) + int(1))
            i_A_res_count = i_A_res_count + int(re_chain_pose_i_0.total_residue())

            re_chain_pose_i_0.dump_pdb(trans_path + '/' + i)

            pose_i = pyrosetta.pose_from_pdb(trans_path + '/' + i)
            chain_res_i = pose_i.pdb_info().short_desc().replace(':','')
            chain_list_i = chain_res_i.split(' ')
            chain_id_i = []

            for j in chain_list_i:
                chain_id_i.append(j[0])

            for k in check_list:
                if k[0:4] == i[0:4] and ('AlphaFold3' in k or 'model' in k):

                    k_H_res_count = int(0)
                    k_L_res_count = int(0)
                    k_A_res_count = int(0)

                    cleanATOM(check_path + '/' + k, trans_path + '/' + k)

                    pose_k_0 = pyrosetta.pose_from_pdb(trans_path + '/' + k)
                    renumber_pdbinfo_based_on_conf_chains(pose_k_0)
                    chain_res_k_0 = pose_k_0.pdb_info().short_desc().replace(':', '')
                    chain_list_k_0 = chain_res_k_0.split(' ')
                    chain_id_k_0 = []

                    for q_0_0 in chain_list_k_0:
                        chain_id_k_0.append(q_0_0[0])

                    chain_txt_k_0 = ''
                    for q_0 in chain_id_k_0:
                        chain_txt_k_0 = chain_txt_k_0 + q_0

                    re_chain_pose_k_0 = Pose()
                    for x in range(len(chain_txt_k_0)):

                        order_k_0 = get_chain_id_from_chain(chain_txt_k_0[x], pose_k_0)
                        sub_pose_k_0 = pose_k_0.split_by_chain()[order_k_0]

                        chain_pose_last_residue = re_chain_pose_k_0.total_residue()
                        if int(chain_pose_last_residue) == 0:
                            re_chain_pose_k_0.assign(sub_pose_k_0)
                        if int(chain_pose_last_residue) != 0:
                            re_chain_pose_k_0.append_pose_by_jump(sub_pose_k_0,jump_anchor_residue=chain_pose_last_residue)
                            re_chain_pose_k_0.update_residue_neighbors()
                            re_chain_pose_k_0.update_pose_chains_from_pdb_chains()
                            re_chain_pose_k_0.conformation().detect_disulfides()

                    renumber_pdbinfo_based_on_conf_chains(re_chain_pose_k_0)

                    k_H_res_count = k_H_res_count + (int(re_chain_pose_k_0.chain_end(get_chain_id_from_chain('A', re_chain_pose_k_0))) - int(
                            re_chain_pose_k_0.chain_begin(get_chain_id_from_chain('A', re_chain_pose_k_0))) + int(1))
                    k_L_res_count = k_L_res_count + (int(re_chain_pose_k_0.chain_end(get_chain_id_from_chain('B', re_chain_pose_k_0))) - int(
                            re_chain_pose_k_0.chain_begin(get_chain_id_from_chain('B', re_chain_pose_k_0))) + int(1))
                    k_A_res_count = k_A_res_count + int(re_chain_pose_k_0.total_residue())

                    re_chain_pose_k_0.dump_pdb(trans_path + '/' + k)

                    pose_k = pyrosetta.pose_from_pdb(trans_path + '/' + k)
                    chain_res_k = pose_k.pdb_info().short_desc().replace(':', '')
                    chain_list_k = chain_res_k.split(' ')
                    chain_id_k = []

                    for l in chain_list_k:
                        chain_id_k.append(l[0])

                    def is_consecutive_alphabetical(chars):
                        for b in range(len(chars) - 1):
                            if ord(chars[b + 1]) != ord(chars[b]) + 1:
                                return False
                        return True

                    if chain_id_i == chain_id_k and is_consecutive_alphabetical(chain_id_i) and is_consecutive_alphabetical(chain_id_k):

                        count_align_ok = 0

                        for o in chain_id_i:

                            order_i = get_chain_id_from_chain(o, pose_i)
                            o_pose_i = pose_i.split_by_chain()[order_i]
                            order_k = get_chain_id_from_chain(o, pose_k)
                            o_pose_k = pose_k.split_by_chain()[order_k]

                            oi_seq = o_pose_i.sequence()
                            ok_seq = o_pose_k.sequence()

                            # Define sequences
                            seq1 = Seq(o_pose_i.sequence())
                            seq2 = Seq(o_pose_k.sequence())

                            # Initialize the aligner
                            aligner = Align.PairwiseAligner()

                            # Perform alignment
                            alignment_score = float(aligner.align(seq1, seq2).score) / float(len(seq1))

                            if alignment_score > 0.95:
                                count_align_ok = count_align_ok + 1

                        if count_align_ok == len(chain_id_i):

                            shutil.copy(trans_path + '/' + k, destination_path + '/' + k[0:4] + '_Abseq1-' + str(k_H_res_count+k_L_res_count) + '---' + 'Agseq' + str(k_H_res_count+k_L_res_count + int(1)) + '-' + str(k_A_res_count) + '_AlphaFold3_' + str(random.randint(0, 10000)) + '.pdb')
                            os.remove(trans_path + '/' + k)

            shutil.copy(trans_path + '/' + i, destination_path + '/' + i[0:4] + '_Abseq1-' + str(i_H_res_count+i_L_res_count) + '---' + 'Agseq' + str(i_H_res_count+i_L_res_count + int(1)) + '-' + str(i_A_res_count) + '_rcsb_' + str(random.randint(0, 10000)) + '.pdb')
            os.remove(trans_path + '/' + i)

    except:
        failed_log.write(str(i)+'\n')
        continue
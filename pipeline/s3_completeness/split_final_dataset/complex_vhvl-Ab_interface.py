import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
from pdb2sql import pdb2sql
from pdb2sql import interface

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

main_path = ROOT + '/7_energies/RCSB_AF3_vhvl'
main_list = os.listdir(main_path)

for i in main_list:
    try:
        file_list = os.listdir(main_path + '/' + i)
        for j in file_list:
            if j == 'Ab_chain.txt':
                Ab_chain = open(main_path+'/'+i+'/'+j, mode='r').readlines()[0].replace('\n', '')
            if j == 'Ag_chain.txt':
                Ags_chain = open(main_path+'/'+i+'/'+j, mode='r').readlines()[0].replace('\n', '')
            if '.pdb' in j:
                pdn2sqlinter = interface(main_path+'/'+i+'/'+j)
                pdb_path = j

        Ab_res_list = []
        for kk in range(len(Ab_chain)):
            for k in range(len(Ags_chain)):
                Ags_Ab = pdn2sqlinter.get_contact_residues(cutoff=6, chain1=Ab_chain[kk], chain2=Ags_chain[k])
                Ab_res_list.append(Ags_Ab[Ab_chain[kk]])

        Ab_res_list_final = Ab_res_list

        Ab_res_list_2 = []
        Ab_res_num = 0
        for s in Ab_res_list_final:
            for q in s:
                if [q[0],q[1]] not in Ab_res_list_2:
                    Ab_res_list_2.append([q[0],q[1]])
                    Ab_res_num  = Ab_res_num + 1


        inter_res_file = open(main_path + '/' + i + '/' + 'Ab_inter_res.csv', 'w+', buffering=1)
        inter_res_file.write(str(Ab_res_list_2))
        inter_res_file.close()

        sfxn = pyrosetta.rosetta.core.scoring.ScoreFunction()
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.fa_elec, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.fa_dun, 0.7)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.hbond_sr_bb, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.hbond_lr_bb, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.hbond_bb_sc, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.hbond_sc, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.fa_atr, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.fa_rep, 0.55)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.fa_sol, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.rama_prepro, 0.45)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.p_aa_pp, 0.6)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.fa_intra_sol, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.yhh_planarity, 0.625)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.fa_intra_rep, 0.005)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.lk_ball_wtd, 1.0)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.pro_close, 1.25)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.dslf_fa13, 1.25)
        sfxn.set_weight(pyrosetta.rosetta.core.scoring.omega, 0.4)

        Abs_pose = pyrosetta.pose_from_pdb(main_path + '/' + i + '/' + pdb_path)

        sfxn.show(Abs_pose)
        from pyrosetta.rosetta.core.scoring import fa_elec, fa_dun, hbond_sr_bb, hbond_lr_bb, hbond_bb_sc, hbond_sc, fa_atr, fa_rep, fa_sol, rama_prepro, p_aa_pp, fa_intra_sol, yhh_planarity, fa_intra_rep, lk_ball_wtd, pro_close, dslf_fa13, omega

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_fa_elec.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_fa_elec.txt')
            file_write_Ab_fa_elec = open(main_path + '/' + i + '/' + 'Ab_fa_elec.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_fa_elec = str(Abs_pose.energies().residue_total_energies(res_id)[fa_elec])
                file_write_Ab_fa_elec.writelines(Ab_fa_elec + '\t')
            file_write_Ab_fa_elec.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_fa_dun.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_fa_dun.txt')
            file_write_Ab_fa_dun = open(main_path + '/' + i + '/' + 'Ab_fa_dun.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_fa_dun = str(Abs_pose.energies().residue_total_energies(res_id)[fa_dun])
                file_write_Ab_fa_dun.writelines(Ab_fa_dun + '\t')
            file_write_Ab_fa_dun.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_hbond_sr_bb.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_hbond_sr_bb.txt')
            file_write_Ab_hbond_sr_bb = open(main_path + '/' + i + '/' + 'Ab_hbond_sr_bb.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_hbond_sr_bb = str(Abs_pose.energies().residue_total_energies(res_id)[hbond_sr_bb])
                file_write_Ab_hbond_sr_bb.writelines(Ab_hbond_sr_bb + '\t')
            file_write_Ab_hbond_sr_bb.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_hbond_lr_bb.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_hbond_lr_bb.txt')
            file_write_Ab_hbond_lr_bb = open(main_path + '/' + i + '/' + 'Ab_hbond_lr_bb.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_hbond_lr_bb = str(Abs_pose.energies().residue_total_energies(res_id)[hbond_lr_bb])
                file_write_Ab_hbond_lr_bb.writelines(Ab_hbond_lr_bb + '\t')
            file_write_Ab_hbond_lr_bb.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_hbond_bb_sc.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_hbond_bb_sc.txt')
            file_write_Ab_hbond_bb_sc = open(main_path + '/' + i + '/' + 'Ab_hbond_bb_sc.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_hbond_bb_sc = str(Abs_pose.energies().residue_total_energies(res_id)[hbond_bb_sc])
                file_write_Ab_hbond_bb_sc.writelines(Ab_hbond_bb_sc + '\t')
            file_write_Ab_hbond_bb_sc.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_hbond_sc.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_hbond_sc.txt')
            file_write_Ab_hbond_sc = open(main_path + '/' + i + '/' + 'Ab_hbond_sc.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_hbond_sc = str(Abs_pose.energies().residue_total_energies(res_id)[hbond_sc])
                file_write_Ab_hbond_sc.writelines(Ab_hbond_sc + '\t')
            file_write_Ab_hbond_sc.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_fa_atr.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_fa_atr.txt')
            file_write_Ab_fa_atr = open(main_path + '/' + i + '/' + 'Ab_fa_atr.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_fa_atr = str(Abs_pose.energies().residue_total_energies(res_id)[fa_atr])
                file_write_Ab_fa_atr.writelines(Ab_fa_atr + '\t')
            file_write_Ab_fa_atr.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_fa_rep.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_fa_rep.txt')
            file_write_Ab_fa_rep = open(main_path + '/' + i + '/' + 'Ab_fa_rep.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_fa_rep = str(Abs_pose.energies().residue_total_energies(res_id)[fa_rep])
                file_write_Ab_fa_rep.writelines(Ab_fa_rep + '\t')
            file_write_Ab_fa_rep.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_fa_sol.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_fa_sol.txt')
            file_write_Ab_fa_sol = open(main_path + '/' + i + '/' + 'Ab_fa_sol.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_fa_sol = str(Abs_pose.energies().residue_total_energies(res_id)[fa_sol])
                file_write_Ab_fa_sol.writelines(Ab_fa_sol + '\t')
            file_write_Ab_fa_sol.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_rama_prepro.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_rama_prepro.txt')
            file_write_Ab_rama_prepro = open(main_path + '/' + i + '/' + 'Ab_rama_prepro.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_rama_prepro = str(Abs_pose.energies().residue_total_energies(res_id)[rama_prepro])
                file_write_Ab_rama_prepro.writelines(Ab_rama_prepro + '\t')
            file_write_Ab_rama_prepro.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_p_aa_pp.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_p_aa_pp.txt')
            file_write_Ab_p_aa_pp = open(main_path + '/' + i + '/' + 'Ab_p_aa_pp.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_p_aa_pp = str(Abs_pose.energies().residue_total_energies(res_id)[p_aa_pp])
                file_write_Ab_p_aa_pp.writelines(Ab_p_aa_pp + '\t')
            file_write_Ab_p_aa_pp.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_fa_intra_sol.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_fa_intra_sol.txt')
            file_write_Ab_fa_intra_sol = open(main_path + '/' + i + '/' + 'Ab_fa_intra_sol.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_fa_intra_sol = str(Abs_pose.energies().residue_total_energies(res_id)[fa_intra_sol])
                file_write_Ab_fa_intra_sol.writelines(Ab_fa_intra_sol + '\t')
            file_write_Ab_fa_intra_sol.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_yhh_planarity.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_yhh_planarity.txt')
            file_write_Ab_yhh_planarity = open(main_path + '/' + i + '/' + 'Ab_yhh_planarity.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_yhh_planarity = str(Abs_pose.energies().residue_total_energies(res_id)[yhh_planarity])
                file_write_Ab_yhh_planarity.writelines(Ab_yhh_planarity + '\t')
            file_write_Ab_yhh_planarity.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_fa_intra_rep.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_fa_intra_rep.txt')
            file_write_Ab_fa_intra_rep = open(main_path + '/' + i + '/' + 'Ab_fa_intra_rep.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_fa_intra_rep = str(Abs_pose.energies().residue_total_energies(res_id)[fa_intra_rep])
                file_write_Ab_fa_intra_rep.writelines(Ab_fa_intra_rep + '\t')
            file_write_Ab_fa_intra_rep.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_lk_ball_wtd.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_lk_ball_wtd.txt')
            file_write_Ab_lk_ball_wtd = open(main_path + '/' + i + '/' + 'Ab_lk_ball_wtd.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_lk_ball_wtd = str(Abs_pose.energies().residue_total_energies(res_id)[lk_ball_wtd])
                file_write_Ab_lk_ball_wtd.writelines(Ab_lk_ball_wtd + '\t')
            file_write_Ab_lk_ball_wtd.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_pro_close.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_pro_close.txt')
            file_write_Ab_pro_close = open(main_path + '/' + i + '/' + 'Ab_pro_close.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_pro_close = str(Abs_pose.energies().residue_total_energies(res_id)[pro_close])
                file_write_Ab_pro_close.writelines(Ab_pro_close + '\t')
            file_write_Ab_pro_close.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_dslf_fa13.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_dslf_fa13.txt')
            file_write_Ab_dslf_fa13 = open(main_path + '/' + i + '/' + 'Ab_dslf_fa13.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_dslf_fa13 = str(Abs_pose.energies().residue_total_energies(res_id)[dslf_fa13])
                file_write_Ab_dslf_fa13.writelines(Ab_dslf_fa13 + '\t')
            file_write_Ab_dslf_fa13.close()
        except:
            continue

        try:
            if os.path.exists(main_path + '/' + i + '/' + 'Ab_omega.txt'):
                os.remove(main_path + '/' + i + '/' + 'Ab_omega.txt')
            file_write_Ab_omega = open(main_path + '/' + i + '/' + 'Ab_omega.txt', 'w')
            Abs_pose_pdb_info = Abs_pose.pdb_info()
            for y in Ab_res_list_2:
                res_id = Abs_pose_pdb_info.pdb2pose(chain=str(y[0]), res=int(y[1]))
                Ab_omega = str(Abs_pose.energies().residue_total_energies(res_id)[omega])
                file_write_Ab_omega.writelines(Ab_omega + '\t')
            file_write_Ab_omega.close()
        except:
            continue

    except:
        continue

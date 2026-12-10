import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import sys
import pandas as pd


whichenergy_list = ['Ag_fa_elec', 'Ag_fa_dun', 'Ag_hbond_sr_bb', 'Ag_hbond_lr_bb', 'Ag_hbond_bb_sc', 'Ag_hbond_sc', 'Ag_fa_atr', 'Ag_fa_rep', 'Ag_fa_sol', 'Ag_rama_prepro', 'Ag_p_aa_pp', 'Ag_fa_intra_sol', 'Ag_yhh_planarity', 'Ag_fa_intra_rep', 'Ag_lk_ball_wtd', 'Ag_pro_close', 'Ag_dslf_fa13', 'Ag_omega']
cutoff_list = ['7_energies']
whichfile_list = ['vhvl_checked']

for whichenergy in whichenergy_list:
    for cutoff in cutoff_list:
        for whichfile in whichfile_list:

            path = ROOT + '/'+cutoff
            output_path = ROOT + '/'+cutoff

            file = open(output_path + '/' + whichfile+'_'+whichenergy+'.csv', 'w+', buffering=1)
            list = os.listdir(path + '/' + whichfile)

            for i in list:
                list2 = os.listdir(path + '/' + whichfile + '/' + i)
                try:
                    if whichenergy+'.txt' in list2:
                        A = open(path + '/' + whichfile + '/' + i + '/' + whichenergy +'.txt', mode='r')
                        As = A.readlines()[0]
                        Ag_s = 0
                        Ag_avg = 0
                        xxx = As.replace('\n','').split('\t')
                        for k in xxx[:-1]:
                            Ag_s = Ag_s + float(k)
                        Ag_avg = Ag_s / float(len(xxx)-1)
                        file.write(i + ',' + 'Ag_avg' + ',' + str(Ag_avg) + ',' + 'Ag_total' + ',' + str(Ag_s) + '\n')
                except:
                    continue
            file.close()

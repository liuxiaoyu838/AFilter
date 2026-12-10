import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import sys
import pandas as pd


whichenergy_list = ['Ab_fa_elec', 'Ab_fa_dun', 'Ab_hbond_sr_bb', 'Ab_hbond_lr_bb', 'Ab_hbond_bb_sc', 'Ab_hbond_sc', 'Ab_fa_atr', 'Ab_fa_rep', 'Ab_fa_sol', 'Ab_rama_prepro', 'Ab_p_aa_pp', 'Ab_fa_intra_sol', 'Ab_yhh_planarity', 'Ab_fa_intra_rep', 'Ab_lk_ball_wtd', 'Ab_pro_close', 'Ab_dslf_fa13', 'Ab_omega']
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
                        Ab_s = 0
                        Ab_avg = 0
                        xxx = As.replace('\n','').split('\t')
                        for k in xxx[:-1]:
                            Ab_s = Ab_s + float(k)
                        Ab_avg = Ab_s / float(len(xxx)-1)
                        file.write(i + ',' + 'Ab_avg' + ',' + str(Ab_avg) + ',' + 'Ab_total' + ',' + str(Ab_s) + '\n')
                except:
                    continue
            file.close()

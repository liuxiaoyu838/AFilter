import os

antibody_format = 'vhvl'

csv_path = 'data_analysis'
csv_list = os.listdir(csv_path)
log_csv = open('log.csv', mode='w+', buffering=1)

energies_list = ['Ab_fa_elec', 'Ab_fa_dun', 'Ab_hbond_sr_bb', 'Ab_hbond_lr_bb', 'Ab_hbond_bb_sc', 'Ab_hbond_sc',
                 'Ab_fa_atr', 'Ab_fa_rep', 'Ab_fa_sol', 'Ab_rama_prepro', 'Ab_p_aa_pp', 'Ab_fa_intra_sol', 'Ab_yhh_planarity',
                 'Ab_fa_intra_rep', 'Ab_lk_ball_wtd', 'Ab_pro_close', 'Ab_dslf_fa13', 'Ab_omega',
                 'Ag_fa_elec', 'Ag_fa_dun', 'Ag_hbond_sr_bb', 'Ag_hbond_lr_bb', 'Ag_hbond_bb_sc', 'Ag_hbond_sc',
                 'Ag_fa_atr', 'Ag_fa_rep', 'Ag_fa_sol', 'Ag_rama_prepro', 'Ag_p_aa_pp', 'Ag_fa_intra_sol', 'Ag_yhh_planarity',
                 'Ag_fa_intra_rep', 'Ag_lk_ball_wtd', 'Ag_pro_close', 'Ag_dslf_fa13', 'Ag_omega']

for j in energies_list:
    log_csv.write(antibody_format + '_' + j)
    log_csv.write(',')
log_csv.write('\n')

for i in csv_list:
    csv_txt = open(csv_path + '/' + i, mode='r').readlines()
    for j in energies_list:
        for k in csv_txt:
            if antibody_format + '_' + j in k:
                log_csv.write(k.split(': ')[1].replace('\n', ''))
                log_csv.write(',')
    log_csv.write('\n')

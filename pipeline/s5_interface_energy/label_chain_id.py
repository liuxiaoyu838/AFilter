import os
import shutil

vhh_path = 'vhh_checked'
vhvl_path = 'vhvl_checked'

old_vhh_chain_id_path = 'old_chain_id/vhh_checked'
old_vhvl_chain_id_path = 'old_chain_id/vhvl_checked'

vhh_list = os.listdir(vhh_path)
vhvl_list = os.listdir(vhvl_path)

for i in vhh_list:
    os.mkdir(vhh_path + '/' + i[:-4])
    shutil.copy(vhh_path + '/' + i, vhh_path + '/' + i[:-4])
    shutil.copy(old_vhh_chain_id_path + '/' + i[:-4] + '/' + 'Ab_chain.txt', vhh_path + '/' + i[:-4])
    shutil.copy(old_vhh_chain_id_path + '/' + i[:-4] + '/' + 'Ag_chain.txt', vhh_path + '/' + i[:-4])

for j in vhvl_list:
    os.mkdir(vhvl_path + '/' + j[:-4])
    shutil.copy(vhvl_path + '/' + j, vhvl_path + '/' + j[:-4])
    shutil.copy(old_vhvl_chain_id_path + '/' + j[:-4] + '/' + 'Ab_chain.txt', vhvl_path + '/' + j[:-4])
    shutil.copy(old_vhvl_chain_id_path + '/' + j[:-4] + '/' + 'Ag_chain.txt', vhvl_path + '/' + j[:-4])
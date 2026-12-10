import os
import shutil

new_dataset_list = open('vhh.csv', mode='r').readlines()
old_train_list = open('vhh_train_set.csv', mode='r').readlines()
old_valid_list = open('vhh_valid_set.csv', mode='r').readlines()

new_train_file = open('New_vhh_train_set.csv', mode='w+', buffering=1)
new_valid_file = open('New_vhh_valid_set.csv', mode='w+', buffering=1)

for i in old_train_list:
    for k in new_dataset_list:
        if i.split(',')[0] == k.split(',')[0]:
            new_train_file.write(k.replace('\n', '') + ',' + i.split(',')[-1].replace('\n', '') + '\n')
            break

for j in old_valid_list:
    for l in new_dataset_list:
        if j.split(',')[0] == l.split(',')[0]:
            new_valid_file.write(l.replace('\n', '') + ',' + j.split(',')[-1].replace('\n', '') + '\n')
            break

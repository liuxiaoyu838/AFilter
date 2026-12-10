import os
import shutil
import re

def has_lowercase_regex(s):
    return bool(re.search(r'[a-z]', s))

def has_digit_regex(s):
    return bool(re.search(r'\d', s))

lower_list = open('rcsb_true_1.csv', mode='r').readlines()
new = open('rcsb_true_2.csv', mode='w+', buffering=1)

for i in lower_list:
    try:
        if has_lowercase_regex(i.split(',')[1]) or has_lowercase_regex(i.split(',')[2]) or has_lowercase_regex(i.split(',')[3]) or has_digit_regex(i.split(',')[1]) or has_digit_regex(i.split(',')[2]) or has_digit_regex(i.split(',')[3]):
            a = 1
        else:
            new.write(i)
    except:
        continue

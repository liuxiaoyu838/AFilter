import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import shutil

main_path = ROOT + '/8_data_analysis'
antibody_mode = 'vhvl'

Energies_path = main_path + '/' + antibody_mode + '/' + antibody_mode + '_energies'
Energies_list = os.listdir(Energies_path)

all_data = open(main_path + '/' + antibody_mode + '_SAbDab_RMSD_DockQ_Energies.csv', 'w+', buffering=1)
pdb_list = open(Energies_path + '/' + antibody_mode + '_Ab_fa_rep.csv', mode='r').readlines()

for i in pdb_list:

    if 'SAbDab' in i:
        rcsb_id = i.split(',')[0]

        txt = ''
        count = 0

        for k in Energies_list:

            Energy_id = k.split(',')[0].replace('.csv', '')
            Energy_list = open(Energies_path + '/' + k, mode='r').readlines()

            for s in Energy_list:

                total_residues_id = s.split(',')[0]

                if rcsb_id == total_residues_id:

                    if count == 0:
                        txt = txt + total_residues_id

                    total_residues_score = float(s.split(',')[4])
                    txt = txt + ',' + Energy_id + ',' + str(total_residues_score)

                    count = 1

        all_data.write(txt + '\n')

all_data.close()

import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import shutil

main_path = ROOT + '/8_data_analysis'
antibody_mode = 'vhvl'

all_data = open(main_path + '/' + antibody_mode + '_RMSD_DockQ_Energies.csv', 'w+', buffering=1)

RMSD_list = open(main_path + '/' + antibody_mode + '/' + 'alphafold3_' + antibody_mode + '_rmsd.csv', mode='r').readlines()
DockQ_list = open(main_path + '/' + antibody_mode + '/' + antibody_mode + '_dockq_score.csv', mode='r').readlines()
Energies_path = main_path + '/' + antibody_mode + '/' + antibody_mode + '_energies'
Energies_list = os.listdir(Energies_path)

for i in RMSD_list:

    txt = ''

    RMSD_id = i.split(',')[0].replace('.pdb', '')
    RMSD_score = float(i.split(',')[1])

    txt = txt + RMSD_id + ',' + 'RMSD_score' + ',' + str(RMSD_score)

    for j in DockQ_list:

        DockQ_id = j.split(',')[0].replace('.json', '')
        if RMSD_id == DockQ_id:

            DockQ_score = float(j.split(',')[2])
            F1_score = float(j.split(',')[4])
            iRMSD_score = float(j.split(',')[6])
            LRMSD_score = float(j.split(',')[8])

            txt = txt + ',' + 'DockQ_score' + ',' + str(DockQ_score)
            txt = txt + ',' + 'F1_score' + ',' + str(F1_score)
            txt = txt + ',' + 'iRMSD_score' + ',' + str(iRMSD_score)
            txt = txt + ',' + 'LRMSD_score' + ',' + str(LRMSD_score)

            for k in Energies_list:

                Energy_id = k.split(',')[0].replace('.csv', '')
                Energy_list = open(Energies_path + '/' + k, mode='r').readlines()

                for s in Energy_list:

                    total_residues_id = s.split(',')[0]

                    if RMSD_id == total_residues_id:

                        total_residues_score = float(s.split(',')[4])
                        txt = txt + ',' + Energy_id + ',' + str(total_residues_score)

    all_data.write(txt + '\n')
all_data.close()

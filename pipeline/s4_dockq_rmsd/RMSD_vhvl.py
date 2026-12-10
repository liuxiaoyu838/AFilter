import os as _os
ROOT = _os.environ.get("AFILTER_ROOT") or _os.path.abspath(
    _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), *[".."]*3))
import os
import pymol
from pymol import cmd
# pymol.finish_launching()

path = ROOT + '/5_RMSD/RCSB_AF3_vhvl'
file = open(ROOT + '/5_RMSD' + '/alphafold3_vhvl_rmsd', 'w+', buffering=1)
filelist = os.listdir(path)

for i in filelist:

    AF3_pdb = ''
    rcsb_pdb = ''

    if 'rcsb' not in i:
        AF3_pdb = i
        cmd.load(path+'/'+i, AF3_pdb)

        for j in filelist:

            if 'rcsb' in j and i[:4] == j[:4]:
                rcsb_pdb = j
                cmd.load(path + '/' + j, rcsb_pdb)
                rmsd = cmd.align(AF3_pdb, rcsb_pdb, cycles=1)
                file.write(i + ';' + str(rmsd[0]) + '\n')

        cmd.delete('all')

file.close()

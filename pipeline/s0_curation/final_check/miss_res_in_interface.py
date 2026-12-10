#!/usr/bin/env python

import os
import shutil

from pdbfixer import PDBFixer
from openmm.app import PDBFile

fixer = PDBFixer(filename='8uhn.pdb')
fixer.findMissingResidues()
a = 1
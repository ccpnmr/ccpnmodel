"""Code for reading Fasta format files

"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Joanna Fox, Morgan Hayward, Victoria A Higman, Luca Mureddu",
               "Eliza Płoskoń, Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")

#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Daniel Thompson $"
__dateModified__ = "$dateModified: 2024-02-21 14:12:21 +0000 (Wed, February 21, 2024) $"
__version__ = "$Revision: 3.2.1 $"
#=========================================================================================
# Created
#=========================================================================================

__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

import re

def parseFastaFile(inputFile):
    """Parse Fasta file and return sequences
    """

    sequences = []
    with open(inputFile, 'r') as f:
        lines = [line.strip() for line in f.readlines() if line.strip()]
        chains = [lines.index(line) for line in lines if line and line[0] == '>']

    for chain in chains:


        # a bit hacky to remove the whitespace/pipe characters
        # if nn := lines[chain][1:].split('|'):
        #     if nn := nn[0].strip():
        #         # check for spaces in name?
        #         # name = nn
        #         name = nn

        name = lines[chain][1:]

        # if the name is just pdb label ignore.
        # (unsure if this is what was wanted - Dan)
        if name == 'pdb|':
            continue

        # Regex to remove unwanted chars and set max char length to 10
        name = re.sub(r"[<>,*^|\s]", '' , name)
        name = re.sub(r"pdb", '', name)[:10]
        if not name:
            name = 'Undefined'

        index = chains.index(chain)
        if index != len(chains) - 1:
            endIndex = chains[index + 1]
            sequences.append([name, ''.join(lines[chain + 1:endIndex])])
        else:
            sequences.append([name, ''.join(lines[chain + 1:])])

    return sequences

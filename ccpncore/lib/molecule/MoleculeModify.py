"""API (data storage) level functionality for creating and modifying molecules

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
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2024-02-22 15:58:34 +0000 (Thu, February 22, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================

__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================
"""Code for generating and modifying Molecules and MolSystems"""

import typing
from ccpn.util.nef import StarIo
from ccpn.util import Common as commonUtil
from ccpnmodel.ccpncore.memops.ApiError import ApiError
from ccpnmodel.ccpncore.lib.chemComp import Io as chemCompIo




#################################################################
#
# Molecule creation
#
##################################################################

def createMolecule(project, sequence: (list, str), molType: str = 'protein', name: str = "Molecule",
                   startNumber: int = 1, isCyclic=False):
    """Descrn: Makes Molecule for a given sequence

       Inputs: Project,List of Words (ChemComp.CcpCode), Word (ChemComp.molType),
       String ( Ccp.Molecule.Molecule.name) Int (first MolResidue.seqCode)

       Output: Molecule
    """

    # ensure name is unique
    i = 0
    ss = name
    while project.findFirstMolecule(name=ss):
        i += 1
        ss = '%s%d' % (name, i)
    if ss != name:
        project._logger.warning(
                "CCPN molecule named %s already exists. New molecule has been named %s" %
                (name, ss))
    name = ss

    molecule = project.newMolecule(name=name)

    try:
        if sequence is None or len(sequence) == 0:
            return molecule
        else:
            molecule.extendMolResidues(sequence, molType=molType, startNumber=startNumber, isCyclic=isCyclic)
    except Exception as e:
        try:
            molecule.delete()
        except:
            pass
        raise e

    return molecule


def _getLinearChemCompData(project, molType, ccpCode, linking):
    """Descrn: Implementation function, specific for addLinearSequence()
       Inputs: Project object, and desired molType, ccpCode, linking (all strings)
       Output: (dd,ll) tuple where dd is a dictionary for passing to the
                MolResidue creation (as **dd), and ll is a list of the linkCodes
                that are different from 'next' and 'prev'
    """

    seqLinks = []
    otherLinkCodes = []

    chemComp = project.findFirstChemComp(molType=molType, ccpCode=ccpCode)

    isOther = False
    if chemComp is None:
        isOther = True
        chemComp = project.findFirstChemComp(molType='other', ccpCode=ccpCode)

    # if chemComp is None:
    # FIXME. This fetching stuff is too black magic.
    # chemComp = chemCompIo.fetchChemComp(project, molType, ccpCode)

    if chemComp is None:
        raise ApiError("No chemComp for %s residue %s" % (molType, ccpCode))

    chemCompVar = chemComp.findFirstChemCompVar(linking=linking, isDefaultVar=True) or \
                  chemComp.findFirstChemCompVar(linking=linking)
    # Note requiring a default var is too strict - not always set for
    # imports from mol2/PDB etc

    if isOther and (chemCompVar is None):
        if linking == 'start':
            linkEnd = chemComp.findFirstLinkEnd(linkCode='next')

        elif linking == 'end':
            linkEnd = chemComp.findFirstLinkEnd(linkCode='prev')

        else:
            linkEnd = None

        if linkEnd:
            otherLinkCodes.append(linkEnd.linkCode)
            chemCompVar = chemComp.findFirstChemCompVar(isDefaultVar=True) or \
                          chemComp.findFirstChemCompVar()

    if chemCompVar is None:
        raise ApiError("No ChemCompVar found for %s:%s linking %s" % (molType, ccpCode, linking))

    molResData = {'chemComp'  : chemComp, 'linking': chemCompVar.linking,
                  'descriptor': chemCompVar.descriptor}

    for linkEnd in chemCompVar.linkEnds:
        code = linkEnd.linkCode

        if code in ('next', 'prev'):
            seqLinks.append(code)
        else:
            otherLinkCodes.append(code)

    if linking == 'start':
        if seqLinks and seqLinks != ['next']:
            raise ApiError("Linking 'start' must have just 'next' linkEnd")

    elif linking == 'end':
        if seqLinks and seqLinks != ['prev']:
            raise ApiError("Linking 'end' must have just 'prev' linkEnd ")

    elif linking != 'middle' or seqLinks not in (['next', 'prev'], ['prev', 'next']):
        raise ApiError("Illegal linking %s with seqLinks %s" % (linking, seqLinks))

    return molResData, otherLinkCodes


def createMoleculeFromNef(project, name: str, sequence: typing.Sequence[dict],
                          fallbackResidueName: str = 'UNK') -> 'Molecule':
    """Create a Molecule from a sequence of NEF row dictionaries (or equivalent).
     """
    from ccpn.util.Logging import getLogger
    from ccpnmodel.ccpncore.lib.chemComp.Io import fetchDummyChemComp
    #Find which chemComps are available in the project. Only with valid chemComp we can make a sequence.
    residueName2chemCompId = {}  #dict of code3Letter: (molType, ccpCode)
    chemComps = project.chemComps
    for cc in chemComps:
        residueName2chemCompId[cc.code3Letter] = (cc.molType, cc.ccpCode)

    # Parse the NEF stretches
    stretches = StarIo.splitNefSequence(sequence)

    # Do a dry-run to check if we recognise all the Residues by their name and add the info needed to create the CCPN chain
    moleculeType = None
    for stretch in stretches:
        for row in stretch:
            residueType = row.get('residue_name')
            found = residueName2chemCompId.get(residueType)
            if found:
                molType, ccpCode = found
                row['ccpCode'] = ccpCode
                row['molType'] = molType
                if molType is not None:
                    moleculeType = molType  #we assume is the same MolType for all. we cannot deal otherwise yet
            else:
                # The residueType provided in the Chain is not available as ChemComp. We replace with an Unknown generic Residue
                getLogger().warn(f'Cannot find the residue "{residueType}. while constructing molecule: {name}"')
                molType = moleculeType if moleculeType else 'dummy'
                ccpCode = 'dummy.' + residueType
                code3Letter = residueType
                chemComp = chemCompIo.fetchDummyChemComp(project, molType=molType, ccpCode=ccpCode, code3Letter=residueType)
                residueName2chemCompId[chemComp.code3Letter] = (chemComp.molType, chemComp.ccpCode)
                row['residue_name'] = code3Letter
                row['ccpCode'] = ccpCode
                row['molType'] = molType

    # make the new Molecule, even the sequence is invalid, otherwise will kill the importer!
    molecule = project.newMolecule(name=name)


    for stretch in stretches:
        # Try setting start number
        sequenceCode = stretch[0]['sequence_code']
        seqCode, seqInsertCode, offset = commonUtil.parseSequenceCode(sequenceCode)
        if seqCode is None:
            startNumber = 1
        else:
            startNumber = seqCode

        # Create new MolResidues
        residueTypes = [row.get('residue_name') for row in stretch]
        molType = set([row.get('molType') for row in stretch]).pop()
        ccpCodes =  [row.get('ccpCode') for row in stretch]

        firstLinking = stretch[0].get('linking')
        if len(ccpCodes) > 1:
            lastLinking = stretch[-1].get('linking')
            if (firstLinking in ('start', 'single', 'nonlinear', 'dummy') or
                    lastLinking == 'end'):
                isCyclic = False
            else:
                # We use isCyclic to set the ends to 'middle'. It gets sorted out below
                isCyclic = True

            molResidues = molecule.extendMolResidues(sequence=ccpCodes, molType=molType, startNumber=startNumber,
                                                     isCyclic=isCyclic)

            # Adjust linking and descriptor
            if isCyclic:
                if firstLinking != 'cyclic' or lastLinking != 'cyclic':
                    # not cyclic after all - remove cyclising link
                    cyclicLink = molResidues[-1].findFirstMolResLinkEnd(linkCode='next').molResLink
                    cyclicLink.delete()
            else:
                if firstLinking != 'start':
                    ff = molResidues[0].chemComp.findFirstChemCompVar
                    chemCompVar = (ff(linking='middle', isDefaultVar=True) or ff(linking='middle'))
                    molResidues[0].__dict__['linking'] = 'middle'
                    molResidues[0].__dict__['descriptor'] = chemCompVar.descriptor
                if lastLinking != 'end':
                    ff = molResidues[-1].chemComp.findFirstChemCompVar
                    chemCompVar = (ff(linking='middle', isDefaultVar=True) or ff(linking='middle'))
                    molResidues[-1].__dict__['linking'] = 'middle'
                    molResidues[-1].__dict__['descriptor'] = chemCompVar.descriptor

        elif len(ccpCodes) ==1:
            molResidues = molecule.extendMolResidues(sequence=ccpCodes, molType=molType, startNumber=startNumber,
                                                     isCyclic=False)
        else:
            continue

        startNumber += len(residueTypes)

    #
    return molecule

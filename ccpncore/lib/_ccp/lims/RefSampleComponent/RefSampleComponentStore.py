"""Functions for insertion into ccp.lims.RefSampleComponent..RefSampleComponentStore

"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2023-10-09 19:41:05 +0100 (Mon, October 09, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpnmodel.ccpncore.api.ccp.molecule.Molecule import Molecule



def fetchMolComponent(self: "RefSampleComponentStore", molecule: Molecule,
                      labeling: str = None) -> "AbstractComponent":
    """fetch or create new MolComponent matching Molecule name and (if not None) labeling
    labeling for new MolComponents default to std
    NB pre-existing RefComponents returned may be of other types (Cell, Substance or Composite)
    if their names match the molecule
    """
    # GWV local import to prevent cycles
    from ccpn.util.Constants import DEFAULT_LABELLING

    name = molecule.name
    if labeling is None:
        labeling = DEFAULT_LABELLING
    result = self.findFirstComponent(name=name, labeling=labeling)

    if result is None:
        # Finalise, so molecule does not change 'underneath' substance
        molecule.isFinalised = True
        # seqString = molecule.seqString  # replace with ccpCode which is much more generic and allows Non-standard residues
        # if not seqString or '*' in seqString:
        #     # Set seqString (one-letter or comma-separated) that allows recreating the molecule
        seqString = ','.join(x.chemComp.ccpCode for x in molecule.sortedMolResidues())

        # Make new MolComponent
        result = self.newMolComponent(name=name, labeling=labeling, synonyms=molecule.commonNames,
                                      details=molecule.details, smiles=molecule.smiles,
                                      empiricalFormula=molecule.empiricalFormula,
                                      molecularMass=molecule.molecularMass,
                                      molType=molecule.molType, seqString=seqString)
    elif result.className != 'MolComponent':
        self.root._logger.error("Molecule %s matches Substance of incorrect type: %s"
                                % (molecule, result))
    #
    return result


def getMolComponent(self: "RefSampleComponentStore", molecule: Molecule,
                      labeling: str = None) -> "AbstractComponent":
    """fetch existing MolComponent matching Molecule name and (if not None) labeling
    """
    # GWV local import to prevent cycles
    from ccpn.util.Constants import DEFAULT_LABELLING
    name = molecule.name
    if labeling is None:
        labeling = DEFAULT_LABELLING
    result = self.findFirstComponent(name=name, labeling=labeling)

    return result

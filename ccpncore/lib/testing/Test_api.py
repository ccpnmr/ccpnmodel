"""Module Documentation here

"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")

#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2021-04-14 19:56:57 +0100 (Wed, April 14, 2021) $"
__version__ = "$Revision: 3.0.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


from ccpnmodel.ccpncore.testing.CoreTesting import CoreTesting
import os
from ccpn.util import Path
TEST_PROJECTS_PATH = os.path.join(Path.getTopDirectory(), 'internal', 'data', 'testProjects')
from ccpnmodel.ccpncore.memops.ApiError import ApiError

class NaNtest(CoreTesting):

  # Path of project to load (None for new project)
  projectPath = None

  def testNaN(self):
    spectrum = self.nmrProject.newEmptySpectrum(isotopeCodes=('1H', '15N', '13C'), name='nanTest')
    self.assertEqual(spectrum.scale, 1.0)
    self.assertEqual(spectrum.name, 'nanTest')

    # test NaN
    self.assertRaises(ApiError,setattr, spectrum, 'scale', float('NaN'))

class CrosslinkUndoTest(CoreTesting):

  # Path of project to load (None for new project)
  projectPath = None

  def test_many_to_one(self):
    root = self.nmrProject.root
    nmrProjects = [root.newNmrProject(name=str(x)) for x in range(6)]
    ms0, ms1, ms2 = [root.newMolSystem(code=str(x)) for x in range(3)]
    ms0.nmrProjects = nmrProjects[:2]
    ms1.nmrProjects = nmrProjects[2:4]
    self.undo.newWaypoint()
    ms1.nmrProjects = nmrProjects[1:3]
    self.assertEquals(ms0.nmrProjects, frozenset((nmrProjects[0],)))
    self.assertEquals(ms1.nmrProjects, frozenset(nmrProjects[1:3]))
    self.assertEquals(set(x for x in nmrProjects if x.molSystem is None), set(nmrProjects[3:]))
    self.undo.undo()
    self.assertEquals(ms0.nmrProjects, frozenset(nmrProjects[:2]))
    self.assertEquals(ms1.nmrProjects, frozenset(nmrProjects[2:4]))
    self.assertEquals(set(x for x in nmrProjects if x.molSystem is None), set(nmrProjects[4:]))

  def test_many_to_one_deletion(self):
    root = self.nmrProject.root
    nmrProjects = [root.newNmrProject(name=str(x)) for x in range(6)]
    ms0 = root.newMolSystem(code='0')
    ms0.nmrProjects = nmrProjects[:4]
    self.undo.newWaypoint()
    ms1 = root.newMolSystem(code='1', nmrProjects=nmrProjects[2:])
    self.assertEquals(ms0.nmrProjects, frozenset(nmrProjects[:2]))
    self.assertEquals(ms1.nmrProjects, frozenset(nmrProjects[2:]))
    self.undo.undo()
    self.assertTrue(ms1.isDeleted)
    self.assertEquals(set(x for x in nmrProjects if x.molSystem is None), set(nmrProjects[4:]))
    self.assertEquals(ms0.nmrProjects, frozenset(nmrProjects[:4]))

  # NB you could have a similar problem with 0..1 <-> 0..1 links, but the only underived,
  # unfrozen example is ccp.molecule.MolStructure.StructureEnsemble.structureGeneration,
  # Which is not in use, so it is not worth teh hassle


  def test_many_to_one_add(self):
    root = self.nmrProject.root
    nmrProjects = [root.newNmrProject(name=str(x)) for x in range(4)]
    ms0, ms1 = [root.newMolSystem(code=str(x)) for x in range(2)]
    ms0.nmrProjects = nmrProjects[:2]
    ms1.nmrProjects = nmrProjects[2:4]
    self.undo.newWaypoint()
    ms1.addNmrProject(nmrProjects[1])
    self.assertEquals(ms0.nmrProjects, frozenset((nmrProjects[0],)))
    self.assertEquals(ms1.nmrProjects, frozenset(nmrProjects[1:4]))
    self.undo.undo()
    self.assertEquals(ms0.nmrProjects, frozenset(nmrProjects[:2]))
    self.assertEquals(ms1.nmrProjects, frozenset(nmrProjects[2:4]))

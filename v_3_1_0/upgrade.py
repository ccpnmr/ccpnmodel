"""
======================COPYRIGHT/LICENSE START==========================

upgrade.py: Data compatibility handling

Copyright (C) 2007-2014 Rasmus Fogh (CCPN project)

=======================================================================
# Licence, Reference and Credits

This library is free software; you can redistribute it and/or
modify it under the terms of the GNU Lesser General Public
License as published by the Free Software Foundation; either
version 2.1 of the License, or (at your option) any later version.

A copy of this license can be found in ../../../../license/LGPL.license.

This library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public
License along with this library; if not, write to the Free Software
Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

======================COPYRIGHT/LICENSE END============================

To obtain more information about this code:

- CCPN website (http://www.ccpn.ac.uk)

- contact Rasmus Fogh (ccpn@bioc.cam.ac.uk)

If you are using this software for academic purposes, we suggest
quoting the following reference:

===========================REFERENCE START=============================
Rasmus H. Fogh, Wayne Boucher, Wim F. Vranken, Anne
Pajon, Tim J. Stevens, T.N. Bhat, John Westbrook, John M.C. Ionides and
Ernest D. Laue (2005). A framework for scientific data modeling and
automated software development. Bioinformatics 21, 1678-1684.
===========================REFERENCE END===============================

"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = ""
__credits__ = ""
__licence__ = ("")
__reference__ = ("")
#=========================================================================================
# Last code modification:
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2021-07-23 19:29:33 +0100 (Fri, July 23, 2021) $"
__version__ = "$Revision: 3.0.4 $"
#=========================================================================================
# Created:
#=========================================================================================
__author__ = "$Author: Ed Brooksbank $"
__date__ = "$Date: 2021-07-23 19:29:33 +0100 (Fri, July 23, 2021) $"
#=========================================================================================
# Start of code
#=========================================================================================

import time
import math
import operator
import collections

from ccpnmodel.ccpncore.lib import CopyData
from ccpnmodel.ccpncore.lib import V2Upgrade
from ccpnmodel.ccpncore.lib import Constants
from ccpnmodel.ccpncore.memops.ApiError import ApiError


versionSequence = ['2.0.a0', '2.0.a1', '2.0.a2', '2.0.a3', '2.0.b1', '2.0.b2', '2.0.b3',
                   '2.0.4', '2.0.5', '2.1.0', '2.1.1', '2.1.2', '3.0.a1', '3.0.2', '3.1.0']
#NBNB version 2.0.6 is a side branch, not on the main version sequence

emptyDict = {}
emptyList = []

# guids of elements that should be treated as old
# Must be kept out of map fixing till the last, as they break it.
elemsTreatedAsOld = set(())

# pairs of element guids that should be treated as matching, e.g. when
# a single element must match with several elements in subclasses
elementPairings = []

# packages that have been moved - need special code for moving stored data:
# ~ Dictionary is {newName:oldName}
movedPackageNames = {}


def extraMapChanges(globalMapping):
    """ Extra map changes specific for a given step
    """
    pass


def correctData(topObj, delayDataDict, toNewObjDict, mapping=None):
    """ update topObj object tree using information in delayDataDict
    May be used either to postprocess a file load (minor upgrade)
    or as part of an in-memory data transfer (major upgrade)

    topObj is the package TopObject in the new tree
    toNewObjDict is _ID:newObj for minor
      and oldObj/oldObjId:newObj for major upgrades
    """

    doGet = delayDataDict.get
    pName = topObj.packageName



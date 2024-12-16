"""API (data storage) level miscellaneous utilities
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Morgan Hayward, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Daniel Thompson",
               "Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")

#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2024-12-16 18:55:07 +0000 (Mon, December 16, 2024) $"
__version__ = "$Revision: 3.3.0.develop $"
#=========================================================================================
# Created
#=========================================================================================

__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os
import json
from collections import OrderedDict
from ccpn.util import Path
from ccpnmodel.ccpncore.memops.metamodel import Constants as metaConstants

apiTopModule = 'ccpnmodel.ccpncore.api'

# def _resetParentLink(apiObject, downLink:str, tag:str, value):
#   """Change single-attribute key of apiObject with property name tag to value
#
#   downLink is the name of the link from parent to obj"""
#
#   parent = apiObject.parent
#   siblings = getattr(parent, downLink)
#   if any(x for x in siblings if x is not apiObject and getattr(x, tag) == value):
#     raise ValueError("Cannot rename %s - pre-existing object with key %s:%s"
#         % apiObject, tag, value)
#
#   oldKey = getattr(apiObject, tag)
#   root = apiObject.root
#   root.__dict__['override'] = True
#
#   # Set up for undo
#   undo = root._undo
#   if undo is not None:
#     undo.increaseBlocking()
#
#   try:
#     parentDict = parent.__dict__[downLink]
#     del parentDict[oldKey]
#     setattr(apiObject, tag, value)
#     parentDict[value] = apiObject
#
#   finally:
#     # reset override and set isModified
#     root.__dict__['override'] = False
#     apiObject.topObject.__dict__['isModified'] = True
#     if undo is not None:
#       undo.decreaseBlocking()
#
#   if undo is not None:
#     undo.newItem(_resetParentLink, _resetParentLink, undoArgs=(apiObject, downLink, tag, oldKey),
#                  redoArgs=(apiObject, downLink, tag, value))
#
#   # call notifiers:


def _resetParentLink(apiObject, downLink:str, keys:OrderedDict):
  """Change apiObject with key attributes and values given in keys (OrderedDIct)

  downLink is the name of the link from parent to obj

  #CCPNINTERNAL
  Used in core.Data, core.Sample, core.SpectrumGroup, core.Substance,
  core.SampleComponent, core.SpectrumHit
  """

  parent = apiObject.parent
  siblings = getattr(parent, downLink)
  if any(x for x in siblings
         if x is not apiObject and all(getattr(x, y) == z for y,z in keys.items())):
    raise ValueError("Cannot rename %s - pre-existing object with keys %s"
        % apiObject, keys)

  undoKeys = OrderedDict((x, getattr(apiObject, x))for x in keys)
  if len(keys) == 1:
    tag = list(keys)[0]
    oldKey = undoKeys[tag]
    newKey = keys[tag]
  else:
    oldKey = tuple(undoKeys.values())
    newKey = tuple(keys.values())
  root = apiObject.root
  root.__dict__['override'] = True

  # Set up for undo
  undo = root._undo
  if undo is not None:
    undo.increaseBlocking()

  try:
    parentDict = parent.__dict__[downLink]
    del parentDict[oldKey]
    for tag, value in keys.items():
      setattr(apiObject, tag, value)
    parentDict[newKey] = apiObject

  finally:
    # reset override and set isModified
    root.__dict__['override'] = False
    apiObject.topObject.__dict__['isModified'] = True
    if undo is not None:
      undo.decreaseBlocking()

  if undo is not None:
    undo.newItem(_resetParentLink, _resetParentLink, undoArgs=(apiObject, downLink, undoKeys),
                 redoArgs=(apiObject, downLink,keys))


# GWV 16/12/24 imported in ccpnmodel.ccpncore.api.memops.Implementation!!!
def getConfigParameter(name):
  """get configuration parameter, from reading configuration file
  """

  file = os.path.join(Path.getTopDirectory(),metaConstants.configFilePath)
  # dd = json.load(open(file))
  with open(file) as inFile:    # ejb - unclosed file error
    dd = json.load(inFile)
  return dd['configuration'].get(name)


def getClassFromFullName(qualifiedName):
  """ Get Api class from fully qualified (dot-separated) name
  """
  pathList = qualifiedName.split('.')
  mod = __import__('.'.join([apiTopModule] + pathList[:-1]),{},{},[pathList[-1]])
  return getattr(mod,pathList[-1])

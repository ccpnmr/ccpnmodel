"""API (data storage) level path and I/O handling utilities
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
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2023-01-10 13:13:08 +0000 (Tue, January 10, 2023) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================

__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os, os.path
import sys

import importlib

from ccpnmodel.ccpncore.memops.metamodel import Constants as metaConstants
from ccpn.util import Path
from ccpnmodel.ccpncore.memops.ApiError import ApiError

fileSuffix = ".xml"
lenFileSuffix = len(fileSuffix)
keySep = '+'

CCPN_DIRECTORY_SUFFIX = Path.CCPN_DIRECTORY_SUFFIX
CCPN_ARCHIVES_DIRECTORY = Path.CCPN_ARCHIVES_DIRECTORY
CCPN_SUMMARIES_DIRECTORY = Path.CCPN_SUMMARIES_DIRECTORY
CCPN_LOGS_DIRECTORY = Path.CCPN_LOGS_DIRECTORY

def addCcpnDirectorySuffix(path:str) -> str:
  """Add ccpn directory suffix ('.ccpn' to path, unless present already"""
  if not path.endswith(CCPN_DIRECTORY_SUFFIX):
    path += CCPN_DIRECTORY_SUFFIX
  return path

def removeCcpnDirectorySuffix(path:str) -> str:
  """Remove ccpn directory suffix ('.ccpn') from path, if present"""
  if path.endswith(CCPN_DIRECTORY_SUFFIX):
    path = path[:-len(CCPN_DIRECTORY_SUFFIX)]
  return path

def getProjectFile(repositoryPath, projectName=None):
  """Get project file given the repositoryPath and optionally the projectName
     (if none given then determined from repositoryPath)
  """

  if not projectName:
    projectName = os.path.basename(removeCcpnDirectorySuffix(repositoryPath))
    
  implDirectory = getImplementationDirectory(repositoryPath)
  
  return Path.joinPath(implDirectory, projectName + fileSuffix)

def getImplementationDirectory(repositoryPath):
  """Get implementation directory from the repositoryPath
  """

  return Path.joinPath(repositoryPath, Path.CCPN_API_DIRECTORY, metaConstants.modellingPackageName,
                       metaConstants.implementationPackageName)

def getTopObjectFile(topObject):
  """Get topObject file name (not path)
  where topObject can be of class MemopsRoot or TopObject
  """

  if topObject.root is topObject:
    # This is MemopsRoot
    result = topObject.name + fileSuffix
  
  else:
    ll = [Path.makeValidCcpnFilePath(str(x)) for x in topObject.getFullKey()]
    ll.append(topObject.guid + fileSuffix)
    result = keySep.join(ll)
  
  return result[-254:]

def getTopObjectPath(topObject):
  """Get topObject (absolute) path
  where topObject can be of class MemopsRoot or TopObject
  """
  
  repositories = topObject.activeRepositories
  if repositories:
    repository = repositories[0]
  else:
    repository = topObject.packageLocator.findFirstRepository()

  repositoryPath = repository.url.getDataLocation()

  result = findTopObjectPath(repositoryPath, topObject)

  return result


def findTopObjectPath(repositoryPath, topObject):
  """Get topObject absolute file path given the repositoryPath, 
  where topObject can be of class MemopsRoot or TopObject.
  
  Will find an existing file fitting the TopObject ID.
  If none is found returns default file name
  """

  suffix = fileSuffix
  lenSuffix = lenFileSuffix
  sep = keySep
  
  if topObject.root is topObject:
    # MemopsRoot
    objId = topObject.name
  else:
    # other TopObject
    objId = topObject.guid
  
  # get default file name
  topObjectDir = Path.joinPath(repositoryPath, Path.CCPN_API_DIRECTORY,
                                *topObject.packageName.split('.'))
  result = Path.joinPath(topObjectDir, getTopObjectFile(topObject))
  
  if not os.path.isfile(result):
    # default file name is not there. Look for alternative file that fits ID 
    if os.path.isdir(topObjectDir):
      for filename in os.listdir(topObjectDir):
        if filename.endswith(suffix):
          if filename.split(sep)[-1][:-lenSuffix] == objId:
            result = os.path.join(topObjectDir, filename)
            break
  
  # return whatever result we have
  return result


def areAllTopObjectsPresent(project):
  """ Input: project
  Output: Boolean - True if all loaded TopObjects exist in storage
  """
  
  # set up
  findLocator = project.findFirstPackageLocator
  anyLocator = findLocator(targetName='any')
  allLocations = {}
  
  # check for topObject presence
  result = True
  for topObject in project.topObjects:
 
    if topObject is not project and not topObject.isLoaded:
 
      # get locations
      locator = findLocator(targetName=topObject.packageName) or anyLocator
      locations = allLocations.get(locator)
      if locations is None:
        locations = [x.url.getDataLocation() for x in locator.repositories]
        allLocations[locator] = locations
 
      # check for file presence
      ll = [Path.CCPN_API_DIRECTORY] + topObject.packageName.split('.')
      ll.append(getTopObjectFile(topObject))
      for location in locations:
        if os.path.isfile(Path.joinPath(location, *ll)):
          # file found
          break
          
      else:
        # no file found
        result = False
        break
  
  # 
  return result

def doesRepositoryContainProject(repositoryPath, projectName=None):
  """Does repositoryPath contain project with specified projectName
     (or default projectName if not specified)?
  """

  projectFile = getProjectFile(repositoryPath, projectName)

  return os.path.exists(projectFile)

def getPossibleProjectFiles(repositoryPath):
  """Get the possible project files given the repositoryPath
  """

  if os.path.isdir(repositoryPath):
    implDirectory = getImplementationDirectory(repositoryPath)
    if os.path.isdir(implDirectory):
      files = os.listdir(implDirectory)
      files = [Path.joinPath(implDirectory, file) for file in files if file.endswith(fileSuffix)]

      return files

  return []

def getTopObjIdFromFileName(fileName, mustBeMultipart=None):
  """Get project name or TopObject guid from file name (relative or absolute)
  Note: TopObject ID is constrained to not need decoding
  """
  basename = os.path.basename(fileName)
  ll = basename.split(keySep)
  
  if mustBeMultipart is None:
    # no check on number of fields
    pass
    
  elif mustBeMultipart:
    # must be multi-field (normal TopObject)
    if len(ll) == 1:
      raise ApiError("TopObject fileName %s lacks field separators %s" 
                     % (fileName, keySep))
                     
  elif len(ll) != 1:
    # must be single field (Implementation)
    raise ApiError("TopObject fileName %s has field separators %s" 
                   % (fileName, keySep))
  
  
  return ll[-1][:-lenFileSuffix]


def _addModuleFunctionsToApiClass(relModuleName, apiClass, rootModuleName='ccpnmodel.ccpncore.lib'):

  # We import from here, to be sure we get the API-contaning directory no matter what
  from ccpnmodel.ccpncore.memops.Path import getPythonDirectory

  moduleName = '%s._%s' % (rootModuleName, relModuleName)
  try:
    module = importlib.import_module(moduleName)
    # sys.stderr.write(f'Imported {moduleName}\n')

  except ImportError:
    ll = moduleName.split('.')
    ll[-1] += '.py'
    _path = os.path.join(getPythonDirectory(), *ll)
    _pathExists = os.path.exists(_path)
    if _pathExists:
      # The file exists, so there must be an error we should know about
      raise RuntimeError(f'Importing {moduleName}: {_path} exists, so there must be an error of some kind')
    else:
      # This happens when there is just no library code for a class - quite common
      pass
      # sys.stderr.write(f'Importing {_path} (does not exist)\n')
    return

  for key in dir(module):

    if key.startswith('_'):
      continue

    value = getattr(module, key)
    # second condition below excludes functions defined in imported modules (like os, etc.)
    # third condition checks whether this is a function (rather than a class, etc.)
    if hasattr(value, '__module__') and value.__module__ == moduleName and callable(value):
      setattr(apiClass, key, value)

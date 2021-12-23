"""Code for recognising and analysing external data formats
No longer in use as of version 3.1.0
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2021-11-29 20:29:05 +0000 (Mon, November 29, 2021) $"
__version__ = "$Revision: 3.0.4 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================
#
# import os
# import tarfile
# from ccpn.util import Path
# from ccpn.util import Common as commonUtil
#
#
# # Spectrum formats
# AZARA = 'Azara'
# BRUKER = 'Bruker'
# FELIX = 'Felix'
# HDF5 = 'Hdf5'
# NMRPIPE = 'NmrPipe'
# NMRVIEW = 'NmrView'
# UCSF = 'UCSF'
# VARIAN = 'Varian'
# XEASY = 'XEASY'
#
# ANSIG = 'ANSIG'
# AUTOASSIGN = 'AutoAssign'
# CCPN = 'CCPN'
# CCPNTARFILE = 'CCPNTARFILE'
# NEF = 'nef'
# SPARKY = 'Sparky'
# NMRDRAW = 'NMRDraw'
# NMRSTAR = 'NMR-STAR'
#
# # Sequence formats
# FASTA = 'Fasta'
#
# # Structure formats
# PDB = 'PDB'
#
# # Macro formats
# PYTHON = 'Python'
#
# #  Look-up formats
# CSV = 'csv'
# JSON = 'json'
# EXCEL = 'Excel'
#
# # We need a better way of reading formats. This is all a part of a bigger mess.
#
# DataTypes = ['Project', 'Spectrum', 'Text', 'Sequence', 'LookupFile', 'Structure', 'Macro']
# SpectrumTypes = ['.hdf5', '.spc', '.ucsf', '1r', '2rr', '3rrr', '4rrrr', 'procpar', '.pipe', '.ft1', '.ft2', '.ft3']
# # this is used only when searching in subdirectories which can contain several different files. NMRPipe can have arbitrary extensions names (renamed by user)
# AdditionalTypes = ['procs']  # issue with adding the procs extension. If a Dir contains eg 1r file and procs file then the spectrum will load twice...
#
#
# # That's way the procs is in a separated group
#
# def _searchSpectraPathsInSubDir(filePath):
#     paths = []
#     if filePath.endswith(tuple(SpectrumTypes + AdditionalTypes)):
#         paths.append(filePath)
#     for dirp, dirn, file in os.walk(filePath):
#         for name in file:
#             path = os.path.join(dirp, name)
#             if path.endswith(tuple(SpectrumTypes)):
#                 paths.append(path)
#     return paths
#
#
# def analyseUrl(filePath, recursiveSearch=True):
#     """ Analyse filePath, and return (dataType, subType, usePath) tuple
#
#     Note:
#     For Bruker and Varian Spectrum data, the usePath returned is the directory containing the spectrum
#     """
#
#     isOk, msg = Path.checkFilePath(filePath)
#     if not isOk:
#         # print (msg)
#         return (None, None, filePath)
#
#     # NOTE:ED - quick fix for calling with aPath object
#     filePath = str(filePath)
#
#     # Deal with directories as input
#     if os.path.isdir(filePath):
#
#         # remove trailing '/',  lest subsequent code fail
#         baseName, junk = os.path.split(filePath)
#         if not junk:
#             filePath = baseName
#
#         # url is a directory
#         fileNames = os.listdir(filePath)
#
#         if filePath.endswith(Path.CCPN_DIRECTORY_SUFFIX) and Path.CCPN_API_DIRECTORY in fileNames:
#             # V3 CCPN Project
#             return ('Project', CCPN, filePath)
#
#         elif 'memops' in fileNames:
#             # V2 CCPN project, or 'ccpnv3' subdirectory of a V3 project (handled downstream)
#
#             # CCPN Project
#             return ('Project', CCPN, filePath)
#
#         elif 'procs' in fileNames:
#
#             # 'Bruker processed spectrum'
#             return ('Spectrum', BRUKER, filePath)
#
#         elif 'procpar' in fileNames:
#
#             # Varian processed spectrum
#             return ('Spectrum', VARIAN, filePath)
#
#
#         else:
#             if recursiveSearch:
#                 paths = _searchSpectraPathsInSubDir(filePath)
#                 return ('Dirs', None, paths)
#
#         # No match
#         return (None, None, filePath)
#
#     if filePath.endswith('.hdf5'):  # TBD: is this what we want?
#         return ('Spectrum', HDF5, filePath)
#
#     elif filePath.endswith('.nef'):
#         # NBNB TODO is this OK? enough?
#         return ('Project', NEF, filePath)
#
#     elif filePath.endswith('.str'):
#         # NBNB TODO:ED is this OK? enough?
#         return ('Project', NMRSTAR, filePath)
#
#     # Set up for further analysis
#     dirName, fileName = os.path.split(filePath)
#
#     # check if this is a par file for an nv file
#     if fileName.endswith('.par'):
#         dataFile = '%s.nv' % os.path.splitext(fileName)[0]
#         dataFilePath = os.path.join(dirName, dataFile)
#         if os.path.exists(dataFilePath):
#             filePath = dataFilePath
#
#     # Check for binary files
#     fileObj = open(filePath, 'rb')
#     firstData = fileObj.read(1024)
#     testData = set([c for c in firstData]) - commonUtil.WHITESPACE_AND_NULL
#     isBinary = (min([ord(chr(c)) for c in testData]) < 32)
#
#     # Deal with binary files
#     if isBinary:
#         # probably binary
#
#         # UCSF spectrum
#         if b'UCSF NMR' in firstData:
#             return ('Spectrum', UCSF, filePath)
#
#         # NMRPIPE spectrum
#         refBytes = [0x40, 0x16, 0x14, 0x7b]
#         qBytes = [ord(chr(c)) for c in firstData[8:12]]
#
#         if qBytes == refBytes:
#             return ('Spectrum', NMRPIPE, filePath)
#
#         qBytes.reverse()
#         if qBytes == refBytes:
#             return ('Spectrum', NMRPIPE, filePath)
#
#         # NMRVIEW spectrum
#         refBytes = ['34', '18', 'AB', 'CD']
#         qBytes = ["%02X" % ord(chr(c)) for c in firstData[:4]]
#
#         if qBytes == refBytes:
#             return ('Spectrum', NMRVIEW, filePath)
#
#         qBytes.reverse()
#         if qBytes == refBytes:
#             return ('Spectrum', NMRVIEW, filePath)
#
#         # BRUKER file
#         if fileName in ('1r', '2rr', '3rrr', '4rrrr', 'procs'):
#             return ('Spectrum', BRUKER, dirName)
#
#         if fileName == 'phasefile':
#             return ('Spectrum', VARIAN, dirName)
#
#         if fileName.endswith('.spc'):
#             return ('Spectrum', AZARA, filePath + '.par')
#
#         from array import array
#
#         vals = array('i')
#         vals.fromstring(firstData[:8])
#         if (0 < vals[0] < 6) and (vals[1] == 1):
#             return ('Spectrum', FELIX, filePath)
#
#         vals.byteswap()
#         if (0 < vals[0] < 6) and (vals[1] == 1):
#             return ('Spectrum', FELIX, filePath)
#
#         if fileName.endswith('.tar.gz') or fileName.endswith('.tgz'):
#             tp = tarfile.open(filePath, 'r')
#             ok = False
#             for tarPath in tp.getnames():
#                 allButTopDirectory = Path.converseSplitPath(tarPath)[1]
#                 oneLevelDownDirectory = Path.converseSplitPath(allButTopDirectory)[0]
#                 if oneLevelDownDirectory in ('ccpnv3', 'memops'):  # v3 and v2 projects, respectively
#                     ok = True
#                     break
#             if ok:
#                 return ('Project', CCPNTARFILE, filePath)
#
#     if filePath.endswith('.csv'):
#         return ('LookupFile', CSV, filePath)
#
#     if filePath.endswith('.json'):
#         from ccpn.util.Layout import isLayoutFile
#
#         if isLayoutFile(filePath):
#             return ('Layout', JSON, filePath)
#
#     if filePath.endswith(('.xls', '.xlsx')):
#         return ('LookupFile', EXCEL, filePath)
#
#     else:
#
#         fileObj.close()
#
#         try:
#             text = open(filePath, 'rU').read()
#         except:
#
#             # error as the file is not uniCode - ejb
#             return (None, None, filePath)
#
#         textblock = '\n'.join([line.strip() for line in text.splitlines()
#                                if not (line and line[0] == '!')])
#
#         # IS THAT ALWAYS THE CASE?
#
#         if filePath.endswith('.fasta') or text.startswith('>'):
#             # FASTA file
#             return ('Sequence', FASTA, filePath)
#         elif filePath.endswith('.py'):
#             return ('Macro', PYTHON, filePath)
#
#         if textblock.startswith('##TITLE'):
#             return ('Spectrum', BRUKER, dirName)
#
#         if textblock.startswith('Version .....'):
#             return (None, XEASY, filePath)
#
#         if fileName == 'procpar':
#             return ('Spectrum', VARIAN, dirName)
#
#         if (('.par' in fileName) and ('ndim ' in textblock) and ('file ' in textblock) and
#                 ('npts ' in textblock) and ('block ' in textblock)):
#             return ('Spectrum', AZARA, filePath)
#
#         if any(line for line in textblock.splitlines() if line.startswith('ATOM  ')):
#             # Assume it is a PDB-type file
#             return ('Structure', PDB, filePath)
#
#         if textblock.startswith('<sparky project file>'):
#             # ejb - new sparky project reader, must be the .proj/.proj.BAK file
#             return ('Project', SPARKY, filePath)
#
#         if textblock.startswith('<sparky save file>'):
#             # ejb - new sparky project reader, must be the .save/.save.BAK file
#             return ('Project', SPARKY, filePath)
#
#         # Default - return as plain text
#         return ('Text', None, filePath)
#
#     # No match
#     return (None, None, filePath)

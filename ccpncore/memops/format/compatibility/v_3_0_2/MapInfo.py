
# Packages, classElements and AbstractDataTypes skipped in new model
# (prefix, typeName, elemName, newGuid, elemType)
skipElements = [
]

# classElements skipped in new model, but available for simple data transfer
# (prefix, typeName, elemName, newGuid, elemMap, valueTypeGuid)
delayElements = [
]

# MetaConstraints added in new model
# (qualifiedName, guid)
newConstraints = [
]

# Mandatory classElements added in new model
# New ClassElements with locard !=0, no default, not derived or Implementation
# (prefix, typeName, elemName, newGuid)
newMandatories = [
 ('GUIT', 'SpectrumView', 'index', 'www.ccpn.ac.uk_EJB_2021-11-08-08:05:42_00001'), 
 ('NMR', 'DataTable', 'nmrProject', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:22_00001'), 
 ('NMR', 'DataTable', 'serial', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:21_00003'), 
 ('NMR', 'DataTableParameter', 'dataTable', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:21_00001'), 
 ('NMR', 'DataTableParameter', 'name', 'www.ccpn.ac.uk_Fogh_2021-03-13-20:00:32_00001'), 
 ('NMRC', 'ViolationTable', 'nmrConstraintStore', 'www.ccpn.ac.uk_EJB_2022-01-07-01:31:29_00001'), 
 ('NMRC', 'ViolationTable', 'serial', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00003'), 
 ('NMRC', 'ViolationTableParameter', 'name', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00008'), 
 ('NMRC', 'ViolationTableParameter', 'violationTable', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00001'), 
]

# Packages, classElements and AbstractDataTypes added in new model
# Optional, i.e. excluding mandatory classElements given above
# (prefix, typeName, elemName, newGuid)
newElements = [
 ('GUIT', 'StripAxis', 'details', 'www.ccpn.ac.uk_EJB_2022-01-08-03:32:52_00001'), 
 ('IMPL', 'DataObject', '_nefId', 'www.ccpn.ac.uk_EJB_2022-01-12-13:21:08_00001'), 
 ('IMPL', 'DataObject', '_objectVersion', 'www.ccpn.ac.uk_EJB_2021-11-03-01:18:04_00001'), 
 ('IMPL', 'DataObject', '_uniqueId', 'www.ccpn.ac.uk_EJB_2021-03-07-09:38:33_00001'), 
 ('IMPL', 'DataObject', 'collectionData', 'www.ccpn.ac.uk_EJB_2022-01-07-21:58:06_00001'), 
 ('NMR', 'DataSource', 'data', 'www.ccpn.ac.uk_Fogh_2021-11-02-18:52:21_00001'), 
 ('NMR', 'DataTable', None, 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:20_00001'), 
 ('NMR', 'DataTable', 'data', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:21_00006'), 
 ('NMR', 'DataTable', 'dataPath', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:21_00005'), 
 ('NMR', 'DataTable', 'dataTableParameters', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:21_00002'), 
 ('NMR', 'DataTable', 'details', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:21_00007'), 
 ('NMR', 'DataTable', 'name', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:21_00004'), 
 ('NMR', 'DataTableParameter', None, 'www.ccpn.ac.uk_Fogh_2021-03-13-20:00:31_00001'), 
 ('NMR', 'DataTableParameter', 'value', 'www.ccpn.ac.uk_Fogh_2021-03-13-20:00:32_00002'), 
 ('NMR', 'NmrProject', '_nextUniqueIdValues', 'www.ccpn.ac.uk_EJB_2021-03-07-09:38:33_00002'), 
 ('NMR', 'NmrProject', 'data', 'www.ccpn.ac.uk_EJB_2021-03-06-08:22:02_00001'), 
 ('NMR', 'NmrProject', 'dataTables', 'www.ccpn.ac.uk_Fogh_2021-03-13-19:38:22_00002'), 
 ('NMR', 'NmrProject', 'versionHistory', 'www.ccpn.ac.uk_EJB_2021-03-08-10:02:41_00001'), 
 ('NMR', 'Note', 'details', 'www.ccpn.ac.uk_EJB_2022-01-08-03:35:32_00001'), 
 ('NMR', 'Peak', 'clusterId', 'www.ccpn.ac.uk_Fogh_2021-03-12-10:21:50_00001'), 
 ('NMR', 'PeakList', 'active', 'www.ccpn.ac.uk_EJB_2022-01-08-18:46:38_00001'), 
 ('NMR', 'ShiftList', 'autoChangeStatic', 'www.ccpn.ac.uk_EJB_2022-01-09-13:36:00_00002'), 
 ('NMR', 'ShiftList', 'data', 'www.ccpn.ac.uk_EJB_2021-03-05-22:58:20_00001'), 
 ('NMR', 'ShiftList', 'static', 'www.ccpn.ac.uk_EJB_2022-01-09-13:36:00_00001'), 
 ('NMRC', 'AbstractConstraint', '_peakNefIds', 'www.ccpn.ac.uk_EJB_2022-01-12-13:21:10_00001'), 
 ('NMRC', 'NmrConstraintStore', 'violationTables', 'www.ccpn.ac.uk_EJB_2022-01-07-01:31:29_00002'), 
 ('NMRC', 'ViolationTable', None, 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:14_00001'), 
 ('NMRC', 'ViolationTable', 'data', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00006'), 
 ('NMRC', 'ViolationTable', 'dataPath', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00005'), 
 ('NMRC', 'ViolationTable', 'details', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00007'), 
 ('NMRC', 'ViolationTable', 'name', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00004'), 
 ('NMRC', 'ViolationTable', 'violationTableParameters', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00002'), 
 ('NMRC', 'ViolationTableParameter', None, 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:14_00002'), 
 ('NMRC', 'ViolationTableParameter', 'value', 'www.ccpn.ac.uk_EJB_2022-01-06-18:06:16_00009'), 
]

# Class elements that exist in both models but that require handcode for
# transfer. E.g. elements that go from derived to non-derived.
# Note that old derivation functions can not be relied on to work during
# data transfer
# (prefix, typeName, elemName, newGuid, elemType)
neutraliseElements = [
]

# Differences between equivalent classElements and AbstractDataTypes :

# name changes
# (prefix, typeName, elemName, newName, newGuid
renames = [
]

# ValueType changes
# change types are : 'ignore': do nothing, 'delay': available for calculation
# (prefix, typeName, elemName, action, newGuid, elemMap, valueTypeGuid)
typeChanges = [
]

# Different elements with matching qualifiedNames
# (element.qName, differentTags, oldGuid, newGuid
nameMatches = [
]

# Differences for matching elements, 
# excluding those where only names and/or valueTypes differ
# (oldElem.qName, newElem.name, oldGuid, newGuid, differentTags
allDiffs = [
 ('cambridge.Dangle.ColorScheme', 'ColorScheme', 'www.ccpn.ac.uk_Fogh_2007-10-01-14:13:59_00005', 'www.ccpn.ac.uk_Fogh_2007-10-01-14:13:59_00005', {'length'}), 
 ('cambridge.WmsProtocol.ParamType', 'ParamType', 'www.ccpn.ac.uk_Fogh_2011-03-22-17:23:22_00006', 'www.ccpn.ac.uk_Fogh_2011-03-22-17:23:22_00006', {'length'}), 
 ('ccp.general.Affiliation.FamilyTitle', 'FamilyTitle', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00021', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00021', {'length'}), 
 ('ccp.general.DataLocation.ComplexStorage', 'ComplexStorage', 'www.ccpn.ac.uk_Fogh_2007-04-04-17:43:15_00003', 'www.ccpn.ac.uk_Fogh_2007-04-04-17:43:15_00003', {'length'}), 
 ('ccp.general.DataLocation.ComponentStatus', 'ComponentStatus', 'www.ccpn.ac.uk_Fogh_2009-06-19-17:41:34_00002', 'www.ccpn.ac.uk_Fogh_2009-06-19-17:41:34_00002', {'length'}), 
 ('ccp.general.DataLocation.DataEncoding', 'DataEncoding', 'www.ccpn.ac.uk_Fogh_2007-04-04-17:43:15_00006', 'www.ccpn.ac.uk_Fogh_2007-04-04-17:43:15_00006', {'length'}), 
 ('ccp.general.DataLocation.MatrixFileType', 'MatrixFileType', 'www.ccpn.ac.uk_Fogh_2009-06-11-15:00:22_00001', 'www.ccpn.ac.uk_Fogh_2009-06-11-15:00:22_00001', {'length'}), 
 ('ccp.general.DataLocation.NumberType', 'NumberType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00034', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00034', {'length'}), 
 ('ccp.general.Instrument.SpectrometerFreq', 'SpectrometerFreq', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:46_00003', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:46_00003', {'length'}), 
 ('ccp.general.Method.ParamType', 'ParamType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:25:09_00031', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:25:09_00031', {'length'}), 
 ('ccp.general.Template.FloatMatrixObject.defaultValue', 'defaultValue', 'www.ccpn.ac.uk_Fogh_2011-03-30-18:03:29_00001', 'www.ccpn.ac.uk_Fogh_2011-03-30-18:03:29_00001', {'defaultValue'}), 
 ('ccp.lims.Sample.AmountUnit', 'AmountUnit', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:44_00006', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:44_00006', {'length'}), 
 ('ccp.lims.Sample.ConcentrationUnit', 'ConcentrationUnit', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:44_00005', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:44_00005', {'length'}), 
 ('ccp.molecule.ChemComp.AtomChirality', 'AtomChirality', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00027', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00027', {'length'}), 
 ('ccp.molecule.ChemComp.BondStereochemistry', 'BondStereochemistry', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00026', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00026', {'length'}), 
 ('ccp.molecule.ChemComp.BondType', 'BondType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00039', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00039', {'length'}), 
 ('ccp.molecule.ChemComp.ChemCompLinking', 'ChemCompLinking', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00025', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00025', {'length'}), 
 ('ccp.molecule.ChemComp.MolType', 'MolType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00024', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00024', {'length'}), 
 ('ccp.molecule.ChemComp.ThreeLetterCode', 'ThreeLetterCode', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00023', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:52_00023', {'length'}), 
 ('ccp.molecule.ChemElement.HalfLifeType', 'HalfLifeType', 'www.ccpn.ac.uk_Fogh_2007-06-07-18:18:10_00002', 'www.ccpn.ac.uk_Fogh_2007-06-07-18:18:10_00002', {'length'}), 
 ('ccp.molecule.MolStructure.EnsembleDataNames', 'EnsembleDataNames', 'www.ccpn.ac.uk_Fogh_2011-04-05-18:06:52_00001', 'www.ccpn.ac.uk_Fogh_2011-04-05-18:06:52_00001', {'length'}), 
 ('ccp.molecule.MolSystem.AtomType', 'AtomType', 'www.ccpn.ac.uk_Fogh_2014-07-31-11:44:56_00002', 'www.ccpn.ac.uk_Fogh_2014-07-31-11:44:56_00002', {'length'}), 
 ('ccp.molecule.Molecule.SecStrucCode', 'SecStrucCode', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:54_00053', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:54_00053', {'length'}), 
 ('ccp.molecule.Molecule.SmilesType', 'SmilesType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:54_00051', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:54_00051', {'length'}), 
 ('ccp.molecule.Symmetry.SymmetryOpCode', 'SymmetryOpCode', 'www.ccpn.ac.uk_Fogh_2008-02-20-18:17:09_00006', 'www.ccpn.ac.uk_Fogh_2008-02-20-18:17:09_00006', {'length'}), 
 ('ccp.nmr.Nmr.DirectNmrChainLinkType', 'DirectNmrChainLinkType', 'www.ccpn.ac.uk_EJB_2018-05-18-14:55:52_00001', 'www.ccpn.ac.uk_EJB_2018-05-18-14:55:52_00001', {'length'}), 
 ('ccp.nmr.Nmr.HExchProtectionType', 'HExchProtectionType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:49_00009', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:49_00009', {'length'}), 
 ('ccp.nmr.Nmr.IntensityType', 'IntensityType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00038', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00038', {'length'}), 
 ('ccp.nmr.Nmr.MultipletType', 'MultipletType', 'www.ccpn.ac.uk_Fogh_2018-04-20-12:17:45_00001', 'www.ccpn.ac.uk_Fogh_2018-04-20-12:17:45_00001', {'length'}), 
 ('ccp.nmr.Nmr.PeakClusterType', 'PeakClusterType', 'www.ccpn.ac.uk_Fogh_2006-12-01-14:37:12_00001', 'www.ccpn.ac.uk_Fogh_2006-12-01-14:37:12_00001', {'length'}), 
 ('ccp.nmr.Nmr.ShiftDifferenceType', 'ShiftDifferenceType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00023', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00023', {'length'}), 
 ('ccp.nmr.Nmr.ShiftRefType', 'ShiftRefType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00033', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00033', {'length'}), 
 ('ccp.nmr.Nmr.StructureGenerationType', 'StructureGenerationType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:50_00002', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:50_00002', {'length'}), 
 ('ccp.nmr.Nmr.T1CoherenceType', 'T1CoherenceType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00039', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:48_00039', {'length'}), 
 ('ccp.nmr.Nmr.T2CoherenceType', 'T2CoherenceType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:49_00001', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:49_00001', {'length'}), 
 ('ccp.nmr.NmrCalc.IoRole', 'IoRole', 'www.ccpn.ac.uk_Fogh_2009-04-16-16:23:57_00007', 'www.ccpn.ac.uk_Fogh_2009-04-16-16:23:57_00007', {'length'}), 
 ('ccp.nmr.NmrCalc.Status', 'Status', 'www.ccpn.ac.uk_Fogh_2009-04-16-16:23:57_00005', 'www.ccpn.ac.uk_Fogh_2009-04-16-16:23:57_00005', {'length'}), 
 ('ccp.nmr.NmrConstraint.ConstraintOrigin', 'ConstraintOrigin', 'www.ccpn.ac.uk_Fogh_2015-03-09-10:31:14_00001', 'www.ccpn.ac.uk_Fogh_2015-03-09-10:31:14_00001', {'length'}), 
 ('ccp.nmr.NmrExpPrototype.ConstantTimeType', 'ConstantTimeType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:45_00031', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:45_00031', {'length'}), 
 ('ccp.nmr.NmrExpPrototype.ExpMeasurementType', 'ExpMeasurementType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:45_00030', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:45_00030', {'enumeration'}), 
 ('ccp.nmr.NmrExpPrototype.ExpTransferType', 'ExpTransferType', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:45_00029', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:45_00029', {'length'}), 
 ('ccpnmr.gui.Task.StripDirection', 'StripDirection', 'www.ccpn.ac.uk_Fogh_2014-11-04-17:39:35_00017', 'www.ccpn.ac.uk_Fogh_2014-11-04-17:39:35_00017', {'length'}), 
 ('memops.Implementation.KeyWord', 'KeyWord', 'www.ccpn.ac.uk_Fogh_2014-03-07-15:48:27_00001', 'www.ccpn.ac.uk_Fogh_2014-03-07-15:48:27_00001', {'documentation', 'length'}), 
 ('memops.Implementation.LongWord', 'LongWord', 'www.ccpn.ac.uk_Fogh_2007-09-12-18:31:28_00003', 'www.ccpn.ac.uk_Fogh_2007-09-12-18:31:28_00003', {'documentation', 'length'}), 
 ('memops.Implementation.StorageFormat', 'StorageFormat', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00054', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00054', {'length'}), 
 ('memops.Implementation.ThreeValueAnswer', 'ThreeValueAnswer', 'www.ccpn.ac.uk_Fogh_2010-11-17-16:21:33_00001', 'www.ccpn.ac.uk_Fogh_2010-11-17-16:21:33_00001', {'length'}), 
 ('memops.Implementation.UrlProtocol', 'UrlProtocol', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00050', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00050', {'length'}), 
 ('memops.Implementation.Word', 'Word', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00037', 'www.ccpn.ac.uk_Fogh_2006-08-16-14:22:53_00037', {'documentation', 'length'}), 
 ('molsim.AnnealProtocol.ScaleFunction', 'ScaleFunction', 'www.ccpn.ac.uk_Fogh_2007-06-05-13:42:05_00008', 'www.ccpn.ac.uk_Fogh_2007-06-05-13:42:05_00008', {'length'}), 
 ('utrecht.Haddock.DielectricType', 'DielectricType', 'www.ccpn.ac.uk_Fogh_2008-02-19-14:00:58_00001', 'www.ccpn.ac.uk_Fogh_2008-02-19-14:00:58_00001', {'length'}), 
 ('utrecht.Haddock.ForceFieldCode', 'ForceFieldCode', 'www.ccpn.ac.uk_Fogh_2008-02-18-17:38:39_00004', 'www.ccpn.ac.uk_Fogh_2008-02-18-17:38:39_00004', {'length'}), 
 ('utrecht.Haddock.HaddockInteraction', 'HaddockInteraction', 'www.ccpn.ac.uk_Fogh_2008-02-27-16:13:11_00003', 'www.ccpn.ac.uk_Fogh_2008-02-27-16:13:11_00003', {'length'}), 
 ('utrecht.Haddock.NonBondedType', 'NonBondedType', 'www.ccpn.ac.uk_Fogh_2007-11-21-18:19:25_00001', 'www.ccpn.ac.uk_Fogh_2007-11-21-18:19:25_00001', {'length'}), 
 ('utrecht.Haddock.ResidueFlexibility', 'ResidueFlexibility', 'www.ccpn.ac.uk_Fogh_2008-02-18-17:38:39_00003', 'www.ccpn.ac.uk_Fogh_2008-02-18-17:38:39_00003', {'length'}), 
 ('utrecht.Haddock.ScoringTerm', 'ScoringTerm', 'www.ccpn.ac.uk_Fogh_2008-02-19-14:00:58_00003', 'www.ccpn.ac.uk_Fogh_2008-02-19-14:00:58_00003', {'length'}), 
 ('utrecht.Haddock.SemiFlexMode', 'SemiFlexMode', 'www.ccpn.ac.uk_Fogh_2009-02-20-13:11:56_00001', 'www.ccpn.ac.uk_Fogh_2009-02-20-13:11:56_00001', {'length'}), 
 ('utrecht.Haddock.Solvent', 'Solvent', 'www.ccpn.ac.uk_Fogh_2007-11-21-18:19:25_00003', 'www.ccpn.ac.uk_Fogh_2007-11-21-18:19:25_00003', {'length'}), 
]

"""Functions for insertion into ccp.nmr.Nmr.Shift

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
__dateModified__ = "$dateModified: 2024-05-29 12:22:35 +0100 (Wed, May 29, 2024) $"
__version__ = "$Revision: 3.2.1 $"
#=========================================================================================
# Created
#=========================================================================================

__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:48 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

import math


def recalculateValue(self: 'Shift', simulatedPeakScale: float = 0.0001) -> float:
    """
    Calculates the value and error for a given shift based upon the
    peaks to which its resonance is assigned. Also sets links to
    appropriate peaks and peak dims. Optional float to scale simulated
    peak contributions (normally so that they have much less influence)

    .. describe:: Input

    Nmr.Shift, Float

    .. describe:: Output

    Float (shift.value)
    """

    # NBNB TBD spectrum dimensions weighting must be added
    # hasApp = hasattr(shift.root, 'application')

    if self.isDeleted:
        return

    shiftList = self.parentList

    if not shiftList.autoUpdate:
        return

    experiments = shiftList.experiments
    resonance = self.resonance
    sum1 = 0.0
    sum2 = 0.0
    N = 0.0
    peakDims = []
    peaks = set([])

    for contrib in resonance.peakDimContribs:

        if contrib.isDeleted:
            # Function may be called during PeakDimContrib deletion
            continue

        peakDim = contrib.peakDim
        peak = peakDim.peak

        if peak.isDeleted or peakDim.isDeleted or peak.figOfMerit == 0.0:
            continue

        peakList = peak.peakList
        experiment = peakList.dataSource.experiment
        if experiment not in experiments:
            continue

        # NBNB TBD peak splittings are not yet handled in V3. TBD add them
        # component = contrib.peakDimComponent
        # if component:
        #   #if isinstance(contrib, Nmr.PeakDimContribN):
        #   if contrib.className ==  'PeakDimContribN':
        #     continue
        #
        #   expDimRef = component.dataDimRef.expDimRef
        #   if expDimRef.unit == shiftList.unit:
        #     # Works for MQ etc
        #     value = getPeakDimComponentSplitting(component)
        #   else:
        #     continue
        #
        # else:
        value = peakDim.realValue

        # NBNB TBD spectrum dimensions weighting must be added
        # if hasApp:
        #   weight = getAnalysisDataDim(peakDim.dataDim).chemShiftWeight
        # else:
        # weight = 1.0
        weight = peak.figOfMerit

        if peakList.isSynthetic:
            weight *= simulatedPeakScale

        peakDims.append(peakDim)
        peaks.add(peak)

        vw = value * weight
        sum1 += vw
        sum2 += value * vw
        N += weight

    if N > 0.0:
        mean = sum1 / N
        mean2 = sum2 / N
        sigma2 = abs(mean2 - (mean * mean))
        sigma = math.sqrt(sigma2)

    else:
        # resonance has run out of contribs
        # - leave it be, even if orphaned
        # or all dataDimWeighting are zero
        self.error = 0.0
        return

    self.value = mean
    self.error = sigma
    self.peaks = peaks
    self.peakDims = peakDims

    return mean


def checkContribs(self: 'Shift') -> bool:
    """
    Check whether the shift has no resonances
    """

    if self.isDeleted:
        return 0

    resonance = self.resonance
    contribs = 0

    for contrib in resonance.peakDimContribs:

        if contrib.isDeleted:
            # Function may be called during PeakDimContrib deletion
            continue

        peakDim = contrib.peakDim
        peak = peakDim.peak

        if peak.isDeleted or peakDim.isDeleted:
            continue

        contribs += 1

    return contribs

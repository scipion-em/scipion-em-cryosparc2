# **************************************************************************
# *
# * Authors: Yunior C. Fonseca Reyna    (cfonseca@cnb.csic.es)
# *
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import os


import pyworkflow.utils as pwutils
from pyworkflow.object import String
from pyworkflow.protocol.params import (PointerParam, FloatParam,
                                        IntParam)

from .protocol_base import ProtCryosparcBase
from ..convert import (convertCs2Star, readSetOfParticles)
from ..utils import (addComputeSectionParams, cryosparcValidate, gpusValidate,
                     enqueueJob, waitForCryosparc, clearIntermediateResults,
                     addSymmetryParam, getSymmetry, copyFiles)


class ProtCryoSparcSymmetryExpansion(ProtCryosparcBase):
    """
    Expands particle datasets according to a specified symmetry group by
    generating symmetry-related orientations for each particle. The protocol
    is designed to increase angular sampling and improve the exploration of
    symmetric conformations in cryo-EM single-particle analysis workflows.

    AI Generated:

    Symmetry Expansion (ProtCryoSparcSymmetryExpansion) — User Manual
        Overview

        The Symmetry Expansion protocol generates multiple symmetry-related
        copies of each particle according to a defined point-group or helical
        symmetry. Its main objective is to expose all equivalent orientations
        hidden by molecular symmetry so that downstream analyses can treat
        each asymmetric unit independently.

        In cryo-EM workflows, this operation is especially important when
        studying local conformational variability within symmetric complexes.
        Many biological assemblies possess rotational or helical symmetry,
        and standard reconstruction procedures typically average all symmetric
        regions together. While this averaging improves signal-to-noise ratio,
        it can also conceal biologically meaningful local heterogeneity.
        Symmetry expansion addresses this limitation by assigning each particle
        to all symmetry-equivalent orientations, enabling focused analysis of
        individual subunits or domains.

        Biological Motivation

        Symmetric macromolecular assemblies are extremely common in structural
        biology, including viral capsids, ion channels, membrane pores,
        filamentous assemblies, molecular motors, and oligomeric enzymes.
        Although these complexes may obey global symmetry, individual subunits
        frequently exhibit local flexibility, partial occupancy, asymmetric
        ligand binding, or conformational transitions.

        Without symmetry expansion, these local differences are averaged across
        all equivalent copies and may become invisible in the final map.
        Symmetry-expanded particles allow downstream focused classification,
        localized refinement, and variability analysis to isolate these subtle
        structural changes.

        This protocol is therefore particularly useful when the biological
        question concerns asymmetric behavior inside an otherwise symmetric
        assembly.

        Inputs and General Workflow

        The protocol requires a particle set with valid projection alignment
        information. These alignments define the orientation of each particle
        relative to the reconstructed structure and are necessary for computing
        the corresponding symmetry-related orientations.

        Users must define the symmetry group associated with the reconstruction.
        Standard cyclic, dihedral, tetrahedral, octahedral, and icosahedral
        symmetries are supported. In addition, helical symmetry parameters may
        be provided for filamentous or helical assemblies.

        During execution, the protocol creates multiple transformed versions
        of every particle according to the selected symmetry operators. The
        resulting expanded particle set preserves the original experimental
        images while assigning new orientation parameters corresponding to
        each symmetry-equivalent view.

        Point-Group Symmetry Expansion

        For standard point-group symmetry, the protocol generates one copy
        of each particle for every symmetry operator in the selected group.
        For example, a particle belonging to a D7 assembly produces multiple
        symmetry-equivalent orientations corresponding to the rotational and
        dihedral operators of that symmetry.

        This approach is especially valuable for focused classification and
        signal subtraction strategies. By expanding the particles first, users
        can later isolate individual asymmetric regions and analyze them as if
        they were independently sampled particles.

        Biological users frequently apply this workflow when studying partial
        occupancy, asymmetric ligand binding, subunit flexibility, or local
        maturation states in otherwise highly symmetric assemblies.

        Helical Symmetry Expansion

        The protocol also supports helical symmetry parameters, including
        helical twist, rise, and symmetry order. These parameters describe
        the geometric relationship between repeating subunits along a filament
        or helical assembly.

        Helical symmetry expansion is particularly useful for filamentous
        systems such as actin, microtubules, amyloid fibrils, or helical viral
        assemblies. In these systems, local structural variability may occur
        along the filament axis even when the global helical organization is
        preserved.

        Correct helical parameters are essential for biologically meaningful
        expansion. These values are typically obtained from the final stages
        of a helical refinement workflow and should reflect the best available
        reconstruction geometry.

        Outputs and Their Interpretation

        The protocol produces a new expanded particle set containing all
        symmetry-related orientations derived from the original particles.
        The particle images themselves remain unchanged, but the associated
        alignment parameters are expanded according to the specified symmetry.

        Biologically, the expanded dataset should not be interpreted as
        containing additional experimental observations. Instead, it provides
        alternative symmetry-equivalent representations of the same particles,
        enabling downstream algorithms to analyze asymmetric features that
        would otherwise remain averaged.

        The expanded particles are commonly used in focused refinement,
        localized masking, signal subtraction, variability analysis, and
        asymmetric classification workflows.

        Practical Recommendations

        Symmetry expansion is most effective when the underlying reconstruction
        already has reliable alignment parameters and accurately determined
        symmetry. Incorrect symmetry assignment or poor alignments can propagate
        systematic errors throughout downstream analyses.

        For local refinement workflows, it is generally advisable to combine
        symmetry expansion with carefully designed masks that isolate the
        biological region of interest. Without focused masking, downstream
        classification may remain dominated by the highly symmetric core of
        the structure.

        Users should also consider the substantial increase in dataset size
        produced by symmetry expansion. Large symmetry groups can multiply the
        number of particles dramatically, increasing computational and storage
        requirements for subsequent processing steps.

        Final Perspective

        Symmetry expansion is a powerful strategy for revealing asymmetric
        biological behavior hidden within globally symmetric cryo-EM assemblies.
        By exposing all symmetry-equivalent orientations, the protocol enables
        detailed investigation of local flexibility, heterogeneous occupancy,
        conformational variability, and subunit-specific interactions. In many
        modern cryo-EM studies, it has become an essential preparatory step
        for high-resolution focused analysis of complex molecular machines.
    """
    _label = 'symmetry expansion'
    _className = "sym_expand"

    def _initialize(self):
        self._createFilenameTemplates()

    def _createFilenameTemplates(self):
        """ Centralize how files are called. """
        myDict = {
            'input_particles': self._getTmpPath('input_particles.star'),
            'out_particles': self._getExtraPath('output_particle.star')
        }
        self._updateFilenamesDict(myDict)

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputParticles', PointerParam,
                      pointerClass='SetOfParticles',
                      pointerCondition='hasAlignmentProj',
                      label="Input particles", important=True,
                      help='Select the experimental particles.')

        addSymmetryParam(form, help="Symmetry String (C, D, I, O, T). E.g. C1,"
                                    "D7, C4, etc. Particles will be "
                                    "symmetry-expanded at this symmetry.")

        form.addParam('sym_twist_deg', FloatParam, default=None,
                      allowsNull=True,
                      label='Helical twist (degrees)',
                      help='Helical twist for symmetry expansion. This can be '
                           'found in the final iteration of the source Helical '
                           'Refinement job streamlog.')

        form.addParam('sym_rise_A', FloatParam, default=None,
                      allowsNull=True,
                      label='Helical rise (A)',
                      help='Helical rise for symmetry expansion. This can be '
                           'found in the final iteration of the source '
                           'Helical Refinement job streamlog.')

        form.addParam('sym_num_rises', IntParam, default=None,
                      allowsNull=True,
                      label='Helical symmetry order (integer)',
                      help='Helical symmetry order for symmetry expansion. '
                           'This can be found in the final iteration of the '
                           'source Helical Refinement job streamlog.')

        # --------------[Compute settings]---------------------------
        form.addSection(label="Compute settings")
        addComputeSectionParams(form, allowMultipleGPUs=False)

    # --------------------------- INSERT steps functions ----------------------

    def _insertAllSteps(self):
        self._createFilenameTemplates()
        self._defineParamsName()
        self._initializeCryosparcProject()
        self._insertFunctionStep(self.convertInputStep)
        self._insertFunctionStep(self.processStep)
        self._insertFunctionStep(self.createOutputStep)

    # --------------------------- STEPS functions ------------------------------

    def processStep(self):
        self.info(pwutils.yellowStr("Symmetry Expansion started..."))
        self.doSymmetryExpansion()

    def createOutputStep(self):
        """
        Create the protocol output. Convert cryosparc file to Relion file
        """
        self._initializeUtilsVariables()
        outputStarFn = self._getFileName('out_particles')
        csOutputFolder = os.path.join(self.projectDir.get(),
                                      self.runSymExp.get())
        csFileName = "particles_expanded.cs"

        # Copy the CS output expanded particles to extra folder
        copyFiles(csOutputFolder, self._getExtraPath(), files=[csFileName])

        csFile = os.path.join(self._getExtraPath(), csFileName)

        argsList = [csFile, outputStarFn]

        convertCs2Star(argsList)
        imgSet = self._getInputParticles()
        self.setFilePattern(imgSet.getFirstItem().getFileName())
        outImgSet = self._createSetOfParticles()
        outImgSet.copyInfo(imgSet)
        outImgSet.setDim(imgSet.getDim())
        self._fillDataFromIter(outImgSet)

        self._defineOutputs(outputParticles=outImgSet)
        self._defineTransformRelation(imgSet, outImgSet)

    def _fillDataFromIter(self, imgSet):
        outImgsFn = 'particles@' + self._getFileName('out_particles')
        readSetOfParticles(outImgsFn, imgSet,
                           postprocessImageRow=self.updateParticlePath,
                           alignType=imgSet.getAlignment(),
                           samplingRate=imgSet.getSamplingRate())

    # --------------------------- INFO functions -------------------------------

    def _validate(self):
        """ Should be overwritten in subclasses to
            return summary message for NORMAL EXECUTION.
        """
        validateMsgs = cryosparcValidate()
        if not validateMsgs:
            validateMsgs = gpusValidate(self.getGpuList(),
                                        checkSingleGPU=True)
        return validateMsgs

    def _summary(self):
        summary = []
        if not hasattr(self, 'outputParticles'):
            summary.append("Output Particles not ready yet.")
        else:
            summary.append("Input Particles: %s" %
                           self.getObjectTag('inputParticles'))
            summary.append(
                "--------------------------------------------------")
            summary.append("Output particles %s" %
                           self.getObjectTag('outputParticles'))
        return summary

    # ---------------Utils Functions-------------------------------------------

    def _defineParamsName(self):
        """ Define a list with all protocol parameters names"""
        self._paramsName = ['sym_symmetry',
                            'sym_twist_deg',
                            'sym_rise_A',
                            'sym_num_rises',
                            'compute_use_ssd']
        self.lane = str(self.getAttributeValue('compute_lane'))

    def doSymmetryExpansion(self):
        """
        Launch a symmetry expansion job
        """
        input_group_connect = {"particles": self.particles.get()}
        params = {}

        for paramName in self._paramsName:
            if paramName == 'sym_symmetry':
                symetryValue = getSymmetry(self.symmetryGroup.get(),
                                           self.symmetryOrder.get())
                params[str(paramName)] = symetryValue
            elif paramName == 'sym_num_rises':
                if self.getAttributeValue(paramName) is not None and int(self.getAttributeValue(paramName)) > 0:
                    params[str(paramName)] = str(self.getAttributeValue(paramName))
            elif self.getAttributeValue(paramName) is not None and float(self.getAttributeValue(paramName)) > 0:
                params[str(paramName)] = str(self.getAttributeValue(paramName))

        # Determinate the GPUs to use (in dependence of
        # the cryosparc version)
        try:
            if not self.useQueueForSteps() and not self.useQueue():  # not using queue system
                gpusToUse = self.getGpuList()
            else:  # using queue system
                gpusToUse = False
        except Exception:
            gpusToUse = False

        runSymExpJob = self._enqueueOrResumeJob('runSymExp', self._className, self.projectName.get(),
                                    self.workSpaceName.get(),
                                    str(params).replace('\'', '"'),
                                    str(input_group_connect).replace('\'', '"'),
                                    self.lane, gpusToUse)

        self.runSymExp = String(runSymExpJob.get())
        self.currenJob.set(self.runSymExp.get())
        self._store(self)

        waitForCryosparc(self.projectName.get(), self.runSymExp.get(),
                         "An error occurred in the particles subtraction process. "
                         "Please, go to cryoSPARC software for more "
                         "details.", self)
        clearIntermediateResults(self.projectName.get(), self.runSymExp.get())


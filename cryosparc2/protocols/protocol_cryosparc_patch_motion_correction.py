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

import glob
import os
import re

import pyworkflow.utils as pwutils
from pwem.objects import Micrograph
from pyworkflow import NEW
from pyworkflow.object import Boolean
from pyworkflow.protocol.params import (PointerParam, FloatParam, BooleanParam, IntParam, EnumParam,
                                        String, LEVEL_ADVANCED)

from .protocol_base import ProtCryosparcBase
from ..utils import (addComputeSectionParams, cryosparcValidate, gpusValidate, doImportMovies,
                     waitForCryosparc, micrographsNeedFlipY, writeMrcFlippedY, getVersionedEnumValue,
                     getCryosparcVersion, parse_version)
from ..constants import V5_0_0

# cryoSPARC's output F-crop factors
# cryoSPARC v4 takes the F-crop factor by its key ('1', '1/2'...), v5 by its value
FCROP_KEYS = ['1', '1/2', '1/4']
FCROP_FACTORS = [1.0, 0.5, 0.25]
FCROP_LABELS = ['1 (no crop)', '1/2', '1/4']
# How each movie link is named, so that cryoSPARC's micrograph tells which movie it comes from
MOVIE_LINK = 'mov%06d_%s'
MOVIE_ID = re.compile(r'mov(\d{6})_')


class ProtCryoSparcPatchMotionCorrection(ProtCryosparcBase):
    """
    Patch-based motion correction estimates and corrects full-frame motion (e.g. stage drift) and sample
    deformation (local motion) of the movies, and gives their dose-weighted micrographs.
    """
    _label = 'patch motion correction'
    _className = "patch_motion_correction_multi"
    _devStatus = NEW

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputMovies', PointerParam, important=True,
                      label=pwutils.Message.LABEL_INPUT_MOVS,
                      pointerClass='SetOfMovies')

        form.addParam('gainRotation', EnumParam, default=0,
                      choices=['no rotation', '90 degrees', '180 degrees', '270 degrees'],
                      label='Rotate gain reference',
                      help='Rotate the gain reference counter-clockwise by this angle, to match the movies. '
                           'Not needed when the gain already matches the movies with MotionCor or Relion: with '
                           'TIFF movies and an MRC gain (or the other way round) the gain is flipped in Y by '
                           'itself, as cryoSPARC reads them upside down from each other.')
        form.addParam('gainFlip', EnumParam, default=0,
                      choices=['no flip', 'left to right (X)', 'top to bottom (Y)'],
                      label='Flip gain reference',
                      help='Flip the gain reference, to match the movies.')

        form.addSection(label='Motion')
        form.addParam('res_max_align', FloatParam, default=5,
                      label='Maximum alignment resolution (A)',
                      help='Maximum resolution (in A) to consider when aligning frames. Generally, between 5A '
                           'and 3A is best.')
        form.addParam('bfactor', FloatParam, default=500,
                      label='B-factor during alignment',
                      help='B-factor that blurs frames before aligning. Generally 500 to 100 is best.')
        form.addParam('frame_start', IntParam, default=0,
                      label='Start frame (included, 0-based)',
                      help='Which frame, starting at zero, to begin motion correction from: the frames before it '
                           'are dropped.')
        form.addParam('frame_end', IntParam, default=None, allowsNull=True,
                      label='End frame (excluded, 0-based)',
                      help='Which frame, starting at zero, not to include, nor any after it. Empty: up to the '
                           'last frame.')
        form.addParam('output_fcrop_factor', EnumParam, default=0, choices=FCROP_LABELS,
                      label='Output F-crop factor',
                      help='Fourier cropping of the micrographs: 1 means no cropping, 1/2 crops to half the '
                           'resolution (e.g. super-resolution movies back to the physical pixel size).')
        form.addParam('override_total_exp', FloatParam, default=None, allowsNull=True,
                      expertLevel=LEVEL_ADVANCED,
                      label='Override total dose (e/A^2)',
                      help='The total dose of the exposure to use instead of the one of the movies (dose per '
                           'frame times the number of frames).')
        form.addParam('variable_dose', BooleanParam, default=False, expertLevel=LEVEL_ADVANCED,
                      label='Allow variable dose',
                      help='Process correctly the movies whose frames have variable dose fractionation.')
        form.addParam('smooth_lambda_cal', FloatParam, default=0.5, expertLevel=LEVEL_ADVANCED,
                      label='Calibrated smoothing',
                      help='Calibrated smoothing constant applied to trajectories.')
        form.addParam('override_K_Z', IntParam, default=None, allowsNull=True, expertLevel=LEVEL_ADVANCED,
                      label='Override knots Z',
                      help='Spline order for the time dimension. Empty: chosen automatically.')
        form.addParam('override_K_Y', IntParam, default=None, allowsNull=True, expertLevel=LEVEL_ADVANCED,
                      label='Override knots Y',
                      help='Spline order for the vertical dimension. Empty: chosen automatically.')
        form.addParam('override_K_X', IntParam, default=None, allowsNull=True, expertLevel=LEVEL_ADVANCED,
                      label='Override knots X',
                      help='Spline order for the horizontal dimension. Empty: chosen automatically.')
        form.addParam('num_std_hot', FloatParam, default=10.0, expertLevel=LEVEL_ADVANCED,
                      label='Hot pixel threshold',
                      help='Pixels at least this many standard deviations away from the mean of their frame are '
                           'replaced with noise before motion correction.')
        form.addParam('tile_extent', IntParam, default=500, expertLevel=LEVEL_ADVANCED,
                      label='Tile extent (A)',
                      help='Physical size of the tiles (patches) used for motion correction.')

        form.addParam('output_f16', BooleanParam, default=False, expertLevel=LEVEL_ADVANCED,
                      label='Save results in 16-bit floating point',
                      help='Halves the disk space of the micrographs, but some programs cannot read them.')
        form.addParam('do_plots', BooleanParam, default=True, expertLevel=LEVEL_ADVANCED,
                      label='Make motion diagnostic plots',
                      help='Plots of the motion trajectories, shown in cryoSPARC.')
        form.addParam('num_plots', IntParam, default=10, expertLevel=LEVEL_ADVANCED,
                      condition='do_plots',
                      label='Number of movies to plot',
                      help='Only make plots for the first this many movies.')

        # --------------[Compute settings]---------------------------
        form.addSection(label="Compute settings")
        form.addParam('memoryfix2', BooleanParam, default=False,
                      label='Low-memory mode',
                      help='Use less GPU memory at the expense of speed, when the GPU runs out of memory. '
                           'The results are the same.')
        addComputeSectionParams(form, allowMultipleGPUs=True)

    # --------------------------- INSERT steps functions -----------------------

    def _insertAllSteps(self):
        self._defineParamsName()
        self._initializeCryosparcProject()
        self._insertFunctionStep(self.convertInputStep)
        self._insertFunctionStep(self.processStep)
        self._insertFunctionStep(self.createOutputStep)

    # --------------------------- STEPS functions ------------------------------

    def convertInputStep(self):
        """ Link the movies (named after their ids) and import them into cryoSPARC. """
        importJob = doImportMovies(self, self._linkMovies())
        self.currenJob = String(str(importJob.get()))
        self.movies = String(str(importJob.get()) + '.imported_movies')
        self._store(self)

    def processStep(self):
        self.info(pwutils.yellowStr("Patch motion correction started..."))
        self.doPatchMotionCorrection()

    def createOutputStep(self):
        """ The dose-weighted micrographs and, as a second output, the not dose-weighted ones, as MotionCor and
        Relion make them, so that they can be used with theirs: cryoSPARC's own micrographs of TIFF movies are
        upside down from those, so they are copied flipped (cryoSPARC's jobs that go back to its micrographs,
        e.g. its reference based motion correction, need them, and the coordinates, upside down again). """
        self.info(pwutils.yellowStr("Create output started..."))
        self._initializeUtilsVariables()
        rows = self._readMicrographs()
        movies = self._getInputMovies()
        if not rows:
            raise Exception("cryoSPARC gave no micrograph. Please, see the job %s in cryoSPARC for details."
                            % self.runPatchMotion.get())

        flip = micrographsNeedFlipY(movies.getFirstItem().getFileName())
        self.micrographsFlippedY = Boolean(flip)
        if flip:
            self.info("cryoSPARC's micrographs of these movies are upside down from MotionCor's and Relion's: "
                      "they are copied flipped in Y")
        outputs = {'outputMicrographsDoseWeighted': 'micrograph_blob'}
        if all(row.get('micrograph_blob_non_dw/path') for row in rows):
            outputs['outputMicrographs'] = 'micrograph_blob_non_dw'
        for outputName, field in outputs.items():
            micSet = self._createSetOfMicrographs(suffix='DoseWeighted' if field == 'micrograph_blob' else '')
            micSet.copyInfo(movies)
            micSet.setSamplingRate(float(rows[0].get(field + '/psize_A') or movies.getSamplingRate()))
            folder = self._getExtraPath(outputName)
            pwutils.makePath(folder)
            for row in rows:
                movie = movies[row['movieId']]
                if movie is None:
                    continue
                source = os.path.join(self.projectDir.get(), row[field + '/path'])
                micName = pwutils.removeExt(movie.getMicName() or os.path.basename(movie.getFileName()))
                link = os.path.join(folder, '%s.mrc' % micName)
                if not flip:
                    pwutils.createLink(source, link)
                elif not os.path.exists(link):  # Kept by a previous execution (Continue)
                    writeMrcFlippedY(source, link + '.tmp')
                    os.replace(link + '.tmp', link)
                mic = Micrograph(location=link)
                mic.setObjId(movie.getObjId())
                mic.setMicName(movie.getMicName())
                mic.setAcquisition(movie.getAcquisition().clone())
                micSet.append(mic)
            micSet.write()
            self._defineOutputs(**{outputName: micSet})
            self._defineSourceRelation(self.inputMovies, micSet)

    # --------------------------- UTILS functions ------------------------------

    def _getInputMovies(self):
        return self.inputMovies.get()

    def _linkMovies(self):
        """ The folder of the movie links, named after each movie's id (cryoSPARC reads .mrc, not .mrcs). """
        folder = self._getExtraPath('movies')
        pwutils.makePath(folder)
        for movie in self._getInputMovies():
            name = os.path.basename(movie.getFileName())
            if name.endswith('.mrcs'):
                name = name[:-1]
            pwutils.createLink(os.path.abspath(movie.getFileName()),
                               os.path.join(folder, MOVIE_LINK % (movie.getObjId(), name)))
        return folder

    def _readMicrographs(self):
        """ [{movieId, micrograph_blob/path, …}] of the micrographs cryoSPARC made, from the job's own .cs files
        (their names change between cryoSPARC versions: the one with the motion is the micrographs output, and
        the movie of each comes from the passthrough of its movies). """
        from cryosparc.dataset import Dataset

        jobFolder = os.path.join(self.projectDir.get(), self.runPatchMotion.get())
        micrographs = movies = None
        for csFile in sorted(glob.glob(os.path.join(jobFolder, '*.cs'))):
            try:
                dataset = Dataset.load(csFile)
            except Exception:
                continue
            fields = set(dataset.fields())
            if 'micrograph_blob/path' in fields and 'rigid_motion/path' in fields:
                micrographs = dataset
            elif 'movie_blob/path' in fields and movies is None:
                movies = dataset
        if micrographs is None:
            return []
        fields = set(micrographs.fields())
        moviePaths = {}
        if 'movie_blob/path' in fields:
            moviePaths = dict(zip(micrographs['uid'], micrographs['movie_blob/path']))
        elif movies is not None:
            moviePaths = dict(zip(movies['uid'], movies['movie_blob/path']))
        rows = []
        for index, uid in enumerate(micrographs['uid']):
            found = MOVIE_ID.search(os.path.basename(str(moviePaths.get(uid, ''))))
            if not found:
                continue
            row = {'movieId': int(found.group(1))}
            for field in ('micrograph_blob', 'micrograph_blob_non_dw'):
                if field + '/path' in fields:
                    row[field + '/path'] = str(micrographs[field + '/path'][index])
                    row[field + '/psize_A'] = float(micrographs[field + '/psize_A'][index])
            rows.append(row)
        return rows

    def _defineParamsName(self):
        """ Define a list with all protocol parameters names"""
        self._paramsName = ['res_max_align', 'bfactor', 'frame_start', 'frame_end', 'override_total_exp',
                            'variable_dose', 'smooth_lambda_cal', 'override_K_Z', 'override_K_Y',
                            'override_K_X', 'memoryfix2', 'output_f16', 'do_plots', 'num_plots']
        # cryoSPARC v4 does not have these parameters
        if parse_version(getCryosparcVersion()) >= parse_version(V5_0_0):
            self._paramsName += ['num_std_hot', 'tile_extent']
        self.lane = str(self.getAttributeValue('compute_lane'))

    def doPatchMotionCorrection(self):
        input_group_connect = {"movies": self.movies.get()}
        # cryoSPARC's denoiser training data are not used here
        params = {'output_half_mics': 'False',
                  'output_fcrop_factor': str(getVersionedEnumValue(self.output_fcrop_factor.get(),
                                                                    FCROP_KEYS, FCROP_FACTORS))}
        for paramName in self._paramsName:
            value = self.getAttributeValue(paramName)
            if value is not None and str(value) != '':
                params[str(paramName)] = str(value)
        try:
            if not self.useQueueForSteps() and not self.useQueue():  # not using queue system
                gpusToUse = self.getGpuList()
                params['compute_num_gpus'] = str(len(gpusToUse))
            else:  # using queue system
                gpusToUse = False
        except Exception:
            gpusToUse = False

        runPatchMotionJob = self._enqueueOrResumeJob('runPatchMotion', self._className,
                                                     self.projectName.get(),
                                                     self.workSpaceName.get(),
                                                     str(params).replace('\'', '"'),
                                                     str(input_group_connect).replace('\'', '"'),
                                                     self.lane, gpusToUse)
        self.runPatchMotion = String(runPatchMotionJob.get())
        self.currenJob.set(runPatchMotionJob.get())
        self._store(self)

        waitForCryosparc(self.projectName.get(),
                         self.runPatchMotion.get(),
                         "An error occurred in the patch motion correction process. "
                         "Please, go to cryoSPARC software for more details.", self)

    # --------------------------- INFO functions -------------------------------
    def _validate(self):
        validateMsgs = cryosparcValidate()
        if validateMsgs:
            return validateMsgs
        movies = self._getInputMovies()
        if movies is not None:
            acquisition = movies.getAcquisition()
            if not acquisition.getDosePerFrame() and self.override_total_exp.get() is None:
                validateMsgs.append('cryoSPARC needs the dose: the movies have no dose per frame, say the '
                                    'total dose in "Override total dose".')
        if not self.useQueueForSteps() and not self.useQueue():
            validateMsgs += gpusValidate(self.getGpuList())
        return validateMsgs

    def _summary(self):
        summary = []
        if self.hasAttribute('outputMicrographsDoseWeighted'):
            summary.append('%d dose-weighted micrographs.' % self.outputMicrographsDoseWeighted.getSize())
        return summary

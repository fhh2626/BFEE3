# plot figures

import math
import os
import pathlib

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy import interpolate

from BFEE2.commonTools.historyPMF import iterHistoryFrames, readCompleteHistory


# an runtime error
# does not have corresponding correction for a pmf
class NoCorrectionFileError(RuntimeError):
    def __init__(self, arg):
        self.args = arg

def isGaWTM(pmfFiles):
    """determine whether the input PMFs indicate Ga-WTM simulations

    Args:
        pmfFiles (list[str]): path to a set of PMFs (and pmf corrections)
    
    Returns:
        bool: GaWTM simulation or not
    """

    for file in pmfFiles:
        fileName = pathlib.Path(file).name
        if fileName.endswith('.reweightamd1.cumulant.pmf') or \
           fileName.endswith('.reweightamd1.reweight.pmf'):
            return True
    return False

def getGaWTMBaseName(filePath):
    """Extract the base name from a GaWTM PMF file or its correction file.
    
    For example:
        'path/to/001.czar.pmf' -> '001'
        'path/to/001.reweightamd1.cumulant.pmf' -> '001'
        'path/to/step1.czar.pmf' -> 'step1'
    
    Args:
        filePath (str): path to the file
    
    Returns:
        str: base name of the file (without extensions)
    """
    fileName = pathlib.Path(filePath).name
    # Remove known GaWTM suffixes
    if fileName.endswith('.reweightamd1.cumulant.pmf'):
        return fileName[:-len('.reweightamd1.cumulant.pmf')]
    elif fileName.endswith('.czar.pmf'):
        return fileName[:-len('.czar.pmf')]
    else:
        # For other PMF files, just remove .pmf extension
        return pathlib.Path(fileName).stem

def getGaWTMBaseNames(filePath):
    """Extract all possible base names from a GaWTM PMF file for flexible matching.
    
    This function returns a list of candidate base names to support flexible pairing.
    For example::

        'path/to/abf_1.abf1.czar.pmf' -> ['abf_1.abf1', 'abf_1']
        'path/to/001.czar.pmf' -> ['001']
        'path/to/step1.abf2.czar.pmf' -> ['step1.abf2', 'step1']
    
    Args:
        filePath (str): path to the file
    
    Returns:
        list[str]: list of possible base names (primary first, then alternatives)
    """
    primaryBaseName = getGaWTMBaseName(filePath)
    candidates = [primaryBaseName]
    
    # Check if the base name contains patterns like .abf1, .abf2, etc.
    # Find the last dot and check if it's followed by 'abf' + digits
    dotIndex = primaryBaseName.rfind('.')
    if dotIndex > 0:
        suffix = primaryBaseName[dotIndex + 1:]
        if suffix.startswith('abf') and suffix[3:].isdigit():
            alternativeBaseName = primaryBaseName[:dotIndex]
            if alternativeBaseName not in candidates:
                candidates.append(alternativeBaseName)
    
    return candidates

def pairGaWTMFiles(pmfFiles):
    """Pair GaWTM PMF files with their corresponding correction files.
    
    This function looks for files with matching base names:
    - xxx.czar.pmf paired with xxx.reweightamd1.cumulant.pmf
    
    Files without a corresponding correction file are returned as unpaired.
    Orphan correction files (without matching czar.pmf) are also returned separately.
    Wrong correction files (.reweightamd1.reweight.pmf instead of .cumulant.pmf) are also detected.
    
    Args:
        pmfFiles (list[str]): list of all PMF file paths (including correction files)
    
    Returns:
        tuple: (paired_list, unpaired_czar_list, orphan_correction_list, other_files, wrong_correction_files)
            paired_list: list of tuples (pmf_file_path, correction_file_path)
            unpaired_czar_list: list of czar.pmf file paths without correction
            orphan_correction_list: list of correction file paths without matching czar.pmf
            other_files: list of other PMF files
            wrong_correction_files: list of .reweightamd1.reweight.pmf files (wrong type)
    """
    return _pairGaWTM(pmfFiles, history=False)


def _pairGaWTM(paths, history):
    names = getGaWTMHistBaseNames if history else getGaWTMBaseNames
    base = getGaWTMHistBaseName if history else getGaWTMBaseName
    czars, corrections, other, wrong = {}, {}, [], []
    for path in paths:
        file = pathlib.Path(path)
        hist = history and file.name.endswith('.reweightamd1.cumulant.hist.pmf')
        if hist or file.name.endswith('.reweightamd1.cumulant.pmf'):
            key = (file.absolute().parent, base(path))
            # Prefer a history correction over its single-frame fallback locally.
            if hist or key not in corrections:
                corrections[key] = (path, hist) if history else (path,)
        elif file.name.endswith('.reweightamd1.reweight.pmf') or (
                history and file.name.endswith('.reweightamd1.reweight.hist.pmf')):
            wrong.append(path)
        elif file.name.endswith('.hist.czar.pmf' if history else '.czar.pmf'):
            czars[path] = names(path)
        else:
            other.append(path)

    # Reserve local matches first, including the .abfN fallback. Different
    # .abfN names may share a correction as before, but duplicate names may not.
    matches = {}
    for path, candidates in czars.items():
        directory = pathlib.Path(path).absolute().parent
        for name in candidates:
            if (directory, name) in corrections:
                matches[path] = (directory, name)
                break
    local = set(matches.values())
    claimed = set()
    for path, candidates in czars.items():
        if path in matches:
            continue
        for name in candidates:
            options = [key for key in corrections if key[1] == name and key not in local]
            if not options:
                continue
            if len(options) != 1 or candidates[0] in claimed:
                raise ValueError(f'Ambiguous GaWTM correction for {path}; select matching files by directory.')
            claimed.add(candidates[0])
            matches[path] = options[0]
            break

    used = set(matches.values())
    paired = [(p, *corrections[matches[p]]) for p in czars if p in matches]
    unpaired = [p for p in czars if p not in matches]
    orphan = [value[0] for key, value in corrections.items() if key not in used]
    return paired, unpaired, orphan, other, wrong

def correctGaWTM(pmfFile, correctionFile=None):
    """read a 1D namd PMF file and correct it using cumulant.pmf file

    Args:
        pmfFile (str): path to the pmf File
        correctionFile (str, optional): path to the correction file. 
            If None, will try to find it in the same directory (legacy behavior).
    
    Returns:
        np.array (N*2): 1D PMF
    """

    pmf = np.loadtxt(pmfFile)
    
    # If correction file is not provided, try to find it (legacy behavior)
    if correctionFile is None:
        correctionFile = pmfFile.replace('.czar.pmf', '') + '.reweightamd1.cumulant.pmf'

    if not os.path.exists(correctionFile):
        raise NoCorrectionFileError(f'{pmfFile} does not have a corresponding correction!')

    correction_data = np.loadtxt(correctionFile)
    correction_interpolate = interpolate.interp1d(correction_data[:,0], correction_data[:,1], fill_value="extrapolate")

    pmf[:,1] += correction_interpolate(pmf[:,0])

    return pmf

def readPMF(pmfFile):
    """read a 1D namd PMF file

    Args:
        pmfFile (str): path to the pmf File

    Returns:
        np.array (N*2): 1D PMF
    """

    return np.loadtxt(pmfFile)

def mergePMF(pmfFiles, *, requireAll=False):
    """merge several PMF files

    Args:
        pmfFiles (list of np.arrays): list of 1D pmfs
        requireAll (bool): reject incompatible windows instead of returning a partial PMF.

    Returns:
        np.array (N*2): merged PMF if the PMFs overlap, pmfFiles[0] otherwise
    """    
    
    numPmfs = len(pmfFiles)
    if requireAll and (not numPmfs or any(p.ndim != 2 or not len(p) or p.shape[1] < 2 for p in pmfFiles)):
        raise ValueError('Cannot merge empty or invalid PMF windows.')
    if requireAll:
        # A single shared endpoint does not establish equal grid spacing.
        widths = [np.diff(p[:, 0]) for p in pmfFiles if len(p) > 1]
        if widths and any(np.any(w <= 0) or not np.allclose(w, widths[0][0], rtol=1e-5, atol=1e-8)
                          for w in widths):
            raise ValueError('Cannot merge PMF windows: grids have incompatible spacing.')
    assert(numPmfs > 0)
    
    # sort pmfs
    pmfSort = [i for i in range(numPmfs)]
    pmfSort.sort(key=lambda x: pmfFiles[x][0][0])
    
    finalPMF = pmfFiles[pmfSort[0]]
    
    if len(pmfFiles) > 1:
        for i in range(1, len(pmfFiles)):
            for j in range(len(finalPMF)):
                if finalPMF[j][0] == pmfFiles[pmfSort[i]][0][0]:
                    # overlapped region
                    if requireAll and not np.array_equal(finalPMF[j:, 0], pmfFiles[pmfSort[i]][:len(finalPMF)-j, 0]):
                        raise ValueError('Cannot merge PMF windows: overlapping grids do not match.')
                    avgDifference = np.average(finalPMF[j:,1:] - pmfFiles[pmfSort[i]][0:len(finalPMF)-j,1:])
                    pmfFiles[pmfSort[i]][:,1:] += avgDifference
                    finalPMF[j:,1:] = (finalPMF[j:,1:] + pmfFiles[pmfSort[i]][0:len(finalPMF)-j,1:]) / 2
                    # other region
                    finalPMF = np.append(finalPMF, pmfFiles[pmfSort[i]][len(finalPMF)-j:], axis=0)
                    break
            else:
                if requireAll:
                    raise ValueError('Cannot merge all PMF windows: check window overlap and grid alignment.')

    finalPMF[:,1] -= finalPMF[:,1].min()

    return finalPMF

def writePMF(pmfFile, pmf):
    """write a 1D namd PMF file

    Args:
        pmfFile (str): path to the pmf File
        pmf (np.array, N*2): pmf to be written
    """

    np.savetxt(pmfFile, pmf, fmt='%g')

# ============== History PMF functions ==============

def isGaWTMHist(pmfFiles):
    """determine whether the input History PMFs indicate Ga-WTM simulations

    Args:
        pmfFiles (list[str]): path to a set of History PMFs (and pmf corrections)
    
    Returns:
        bool: GaWTM simulation or not
    """
    for file in pmfFiles:
        fileName = pathlib.Path(file).name
        # Check for correction files (correct or wrong type)
        if fileName.endswith('.reweightamd1.cumulant.hist.pmf') or \
           fileName.endswith('.reweightamd1.cumulant.pmf') or \
           fileName.endswith('.reweightamd1.reweight.hist.pmf') or \
           fileName.endswith('.reweightamd1.reweight.pmf'):
            return True
    return False

def getGaWTMHistBaseName(filePath):
    """Extract the base name from a GaWTM History PMF file or its correction file.
    
    For example:
        'path/to/001.hist.czar.pmf' -> '001'
        'path/to/001.reweightamd1.cumulant.hist.pmf' -> '001'
        'path/to/001.reweightamd1.cumulant.pmf' -> '001'
        'path/to/step1.hist.czar.pmf' -> 'step1'
    
    Args:
        filePath (str): path to the file
    
    Returns:
        str: base name of the file (without extensions)
    """
    fileName = pathlib.Path(filePath).name
    # Remove known GaWTM history suffixes (order matters - check longer first)
    if fileName.endswith('.reweightamd1.cumulant.hist.pmf'):
        return fileName[:-len('.reweightamd1.cumulant.hist.pmf')]
    elif fileName.endswith('.reweightamd1.cumulant.pmf'):
        return fileName[:-len('.reweightamd1.cumulant.pmf')]
    elif fileName.endswith('.hist.czar.pmf'):
        return fileName[:-len('.hist.czar.pmf')]
    else:
        # For other PMF files, try to remove common extensions
        if fileName.endswith('.hist.pmf'):
            return fileName[:-len('.hist.pmf')]
        return pathlib.Path(fileName).stem

def getGaWTMHistBaseNames(filePath):
    """Extract all possible base names from a GaWTM History PMF file for flexible matching.
    
    This function returns a list of candidate base names to support flexible pairing.
    For example::

        'path/to/abf_1.abf1.hist.czar.pmf' -> ['abf_1.abf1', 'abf_1']
        'path/to/001.hist.czar.pmf' -> ['001']
    
    Args:
        filePath (str): path to the file
    
    Returns:
        list[str]: list of possible base names (primary first, then alternatives)
    """
    primaryBaseName = getGaWTMHistBaseName(filePath)
    candidates = [primaryBaseName]
    
    # Check if the base name contains patterns like .abf1, .abf2, etc.
    # Find the last dot and check if it's followed by 'abf' + digits
    dotIndex = primaryBaseName.rfind('.')
    if dotIndex > 0:
        suffix = primaryBaseName[dotIndex + 1:]
        if suffix.startswith('abf') and suffix[3:].isdigit():
            alternativeBaseName = primaryBaseName[:dotIndex]
            if alternativeBaseName not in candidates:
                candidates.append(alternativeBaseName)
    
    return candidates

def pairGaWTMHistFiles(pmfFiles):
    """Pair GaWTM History PMF files with their corresponding correction files.
    
    This function looks for files with matching base names:
    - xxx.hist.czar.pmf paired with xxx.reweightamd1.cumulant.hist.pmf or xxx.reweightamd1.cumulant.pmf
    
    Files without a corresponding correction file are returned as unpaired.
    Orphan correction files (without matching hist.czar.pmf) are also returned separately.
    Wrong correction files (.reweightamd1.reweight.pmf instead of .cumulant.pmf) are also detected.
    
    Args:
        pmfFiles (list[str]): list of all History PMF file paths (including correction files)
    
    Returns:
        tuple: (paired_list, unpaired_czar_list, orphan_correction_list, other_files, wrong_correction_files)

        ``paired_list`` is a list of tuples
        ``(pmf_file_path, correction_file_path, is_hist_correction)``.
        ``is_hist_correction`` is True if correction is .hist.pmf and False if
        it is a single-frame .pmf. Other returned lists contain unpaired
        hist.czar.pmf files, orphan correction files, other PMF files, and
        wrong .reweightamd1.reweight.pmf correction files.
    """
    return _pairGaWTM(pmfFiles, history=True)

def readHistPMF(histPmfFile):
    """Read a History PMF file and return a list of PMF frames.
    
    Each frame is a 2D numpy array with shape (N, 2) where N is the number of points.
    
    Args:
        histPmfFile (str): path to the history PMF file
    
    Returns:
        list[np.array]: list of PMF frames, each as (N, 2) array
    """
    with open(histPmfFile, 'r', encoding='utf-8') as f:
        return [frame for frame, _ in iterHistoryFrames(f)]

def correctGaWTMHist(histPmfFile, correctionFile, is_hist_correction=True, *, on_warning=None, keep_slots=False):
    """Apply GaWTM correction to a History PMF file.
    
    Args:
        histPmfFile (str): path to the history PMF file (.hist.czar.pmf)
        correctionFile (str): path to the correction file
        is_hist_correction (bool): True if correction file is history format (.hist.pmf),
            False if single-frame format (.pmf)
    
    Returns:
        list[np.array]: list of corrected PMF frames
    """
    pmf_frames = readCompleteHistory(histPmfFile, on_warning=on_warning, keep_slots=True)
    
    if not os.path.exists(correctionFile):
        raise NoCorrectionFileError(f'{histPmfFile} does not have a corresponding correction!')
    
    if is_hist_correction:
        # History correction file - apply frame by frame
        correction_frames = readCompleteHistory(correctionFile, on_warning=on_warning, keep_slots=True)
        
        if len(correction_frames) != len(pmf_frames):
            pmf_frames, correction_frames = _alignHistorySlots(
                [pmf_frames, correction_frames], len(pmf_frames))
        
        corrected_frames = []
        for i, pmf in enumerate(pmf_frames):
            correction = correction_frames[i]
            if pmf is None or correction is None:
                if keep_slots:
                    corrected_frames.append(None)
                continue
            correction_interp = interpolate.interp1d(
                correction[:, 0], correction[:, 1], fill_value="extrapolate"
            )
            corrected = pmf.copy()
            corrected[:, 1] += correction_interp(pmf[:, 0])
            corrected_frames.append(corrected)
        
        if not any(frame is not None for frame in corrected_frames):
            raise ValueError('No complete matching PMF and correction frames.')
        return corrected_frames
    else:
        # Single-frame correction file - apply same correction to all frames
        corrections = readCompleteHistory(correctionFile, on_warning=on_warning, keep_slots=True)
        if len(corrections) != 1:
            raise ValueError(f'Expected one correction frame in {correctionFile}')
        correction_data = corrections[0]
        correction_interp = interpolate.interp1d(
            correction_data[:, 0], correction_data[:, 1], fill_value="extrapolate"
        )
        
        corrected_frames = []
        for pmf in pmf_frames:
            if pmf is None:
                if keep_slots:
                    corrected_frames.append(None)
                continue
            corrected = pmf.copy()
            corrected[:, 1] += correction_interp(pmf[:, 0])
            corrected_frames.append(corrected)
        
        return corrected_frames

def _alignHistorySlots(histories, target):
    # BFEE writes PMF and correction frames at the same interval. A truncated
    # frame is a missing time slot, not a reason to stretch the other histories.
    if any(frame is None for history in histories for frame in history):
        length = max(map(len, histories))
        return [list(history) + [None] * (length - len(history)) for history in histories]
    return interpolateHistPMFFrames(histories, target)


def interpolateHistPMFFrames(all_hist_pmfs, target_num_frames):
    """Interpolate history PMF frames to a target number of frames.
    
    Each PMF file may have different number of frames. This function interpolates
    the frame values to achieve a uniform frame count across all files.
    
    Args:
        all_hist_pmfs (list[list[np.array]]): list of history PMFs, each is a list of frames
        target_num_frames (int): target number of frames to interpolate to
    
    Returns:
        list[list[np.array]]: interpolated history PMFs with uniform frame count
    """
    interpolated = []
    
    for hist_pmf in all_hist_pmfs:
        num_frames = len(hist_pmf)
        
        if num_frames == target_num_frames:
            interpolated.append(hist_pmf)
            continue
        
        if num_frames == 0:
            interpolated.append([])
            continue
        
        # Create interpolated frames
        new_frames = []
        for target_idx in range(target_num_frames):
            # Calculate the source frame index (floating point)
            source_idx = target_idx * (num_frames - 1) / (target_num_frames - 1) if target_num_frames > 1 else 0
            
            # Get the two neighboring frames for interpolation
            lower_idx = int(source_idx)
            upper_idx = min(lower_idx + 1, num_frames - 1)
            
            # Interpolation weight
            weight = source_idx - lower_idx
            
            lower_frame = hist_pmf[lower_idx]
            upper_frame = hist_pmf[upper_idx]
            
            if lower_frame is None or (weight != 0 and upper_frame is None):
                # Do not interpolate through a missing time slot.
                new_frames.append(None)
            elif weight == 0 or lower_idx == upper_idx:
                # No interpolation needed
                new_frames.append(lower_frame.copy())
            else:
                # Interpolate y values (x values should be the same across frames)
                # But to be safe, we interpolate upper_frame to lower_frame's x-coordinates
                upper_interp = interpolate.interp1d(
                    upper_frame[:, 0], upper_frame[:, 1], fill_value="extrapolate"
                )
                
                new_frame = lower_frame.copy()
                new_frame[:, 1] = (1 - weight) * lower_frame[:, 1] + weight * upper_interp(lower_frame[:, 0])
                new_frames.append(new_frame)
        
        interpolated.append(new_frames)
    
    return interpolated

def mergeHistPMF(all_hist_pmfs, *, requireAll=False):
    """Merge multiple history PMF files frame-by-frame.
    
    Each input is a list of frames (from different PMF windows).
    The function first interpolates all to have the same number of frames,
    then merges each frame using the standard mergePMF function.
    
    Args:
        all_hist_pmfs (list[list[np.array]]): list of history PMFs, 
            each is a list of frames from one window
        requireAll (bool): require every window to participate in every merged frame.
    
    Returns:
        list[np.array]: merged history PMF (list of merged frames)
    """
    if requireAll and (not all_hist_pmfs or any(not len(frames) for frames in all_hist_pmfs)):
        raise ValueError('Cannot merge empty history PMF windows.')
    if not all_hist_pmfs:
        return []
    
    # Find the maximum number of frames
    max_frames = max(len(hist_pmf) for hist_pmf in all_hist_pmfs)
    
    if max_frames == 0:
        return []
    
    # Retain real time slots if any window has a truncated frame.
    interpolated = _alignHistorySlots(all_hist_pmfs, max_frames)
    
    # Merge frame-by-frame
    merged_frames = []
    for frame_idx in range(max_frames):
        # Collect the same frame from all windows
        frames_to_merge = [hist_pmf[frame_idx] for hist_pmf in interpolated if hist_pmf]
        
        if frames_to_merge and all(frame is not None for frame in frames_to_merge):
            merged = mergePMF(frames_to_merge, requireAll=requireAll)
            merged_frames.append(merged)
    
    if requireAll and not merged_frames:
        raise ValueError('No complete matching History PMF frames.')
    return merged_frames

def writeHistPMF(histPmfFile, frames):
    """Write a History PMF file.
    
    Args:
        histPmfFile (str): path to the output history PMF file
        frames (list[np.array]): list of PMF frames to write
    """
    with open(histPmfFile, 'w') as f:
        for frame_idx, frame in enumerate(frames):
            # Write frame header (similar to original format)
            f.write(f'# 1\n')
            if len(frame) > 0:
                x_min = frame[0, 0]
                x_max = frame[-1, 0]
                dx = (x_max - x_min) / (len(frame) - 1) if len(frame) > 1 else 0.1
                f.write(f'#  {x_min:.14e}  {dx:.14e}         {len(frame)}  0\n')
            f.write('\n')
            
            # Write data
            for row in frame:
                f.write(f'  {row[0]:.14e}   {row[1]:.14e}\n')
            
            # Add blank line between frames
            f.write('\n')

def plotPMF(pmf):
    """plot a pmf

    Args:
        pmf (np.array, N*2): pmf to be plotted
    """
    
    plt.plot(pmf[:,0], pmf[:,1])
    plt.xlabel('Transition coordinate')
    plt.ylabel('ΔG (kcal/mol)')
    plt.show()

def plotHysteresis(forwardProfile, backwardProfile):
    """plot the profile describing the hysteresis between forward and backward
       simulations

    Args:
        forwardProfile (np.array, N*2): forward free-energy profile to be plotted
        backwardProfile (np.array, N*2): backward free-energy profile to be plotted
    """
    
    plt.plot(forwardProfile[:,0], forwardProfile[:,1], label='Forward')
    plt.plot(backwardProfile[:,0], backwardProfile[:,1], label='Backward')
    plt.xlabel('Lambda')
    plt.ylabel('ΔG (kcal/mol)')
    plt.legend()
    plt.show()

def saveHysteresis(forwardProfile, backwardProfile, filePath):
    """save the hysteresis data to a text file

    Args:
        forwardProfile (np.array, N*2): forward free-energy profile data
        backwardProfile (np.array, N*2): backward free-energy profile data
        filePath (str): path to save the data file
    """
    
    # Combine forward and backward data into a single array
    # Format: Lambda, Forward_dG, Backward_dG
    combined_data = np.column_stack([
        forwardProfile[:,0], 
        forwardProfile[:,1], 
        backwardProfile[:,1]
    ])
    header = 'Lambda\tForward_dG(kcal/mol)\tBackward_dG(kcal/mol)'
    np.savetxt(filePath, combined_data, fmt='%g', header=header, delimiter='\t')

def calcRMSD(inputArray):
    """calculate RMSD of a np.array with respect to (0,0,0,...0)

    Args:
        inputArray (1D np.array): the input array

    Returns:
        float: RMSD of a np.array with respect to (0,0,0,...0)
    """    

    sumG2 = sum(map(lambda x: x * x, inputArray))
    return math.sqrt(sumG2 / len(inputArray))

def readFrame(input):
    """read a frame of Colvars hist file and calculate its RMSD with respect to zero array

    Args:
        input (python file object): input object

    Returns:
        float: RMSD with respect to zero array
    """

    item = next(iterHistoryFrames(input), None)
    if item is None:
        return False
    frame, _ = item
    return calcRMSD(frame[:, 1])

def parseHistFile(histPath, *, on_warning=None):
    """parse a hist.czar.pmf file and return frame-RMSD list

    Args:
        histPath (str): path to a hist.czar.pmf file

    Returns:
        1D np.array: time evolution of RMSD with respect to zero array
    """    
    
    return [calcRMSD(frame[:, 1]) for frame in readCompleteHistory(histPath, on_warning=on_warning)]

def plotConvergence(rmsdList):
    """plot the time evolution of PMF rmsd

    Args:
        rmsdList (list or 1D np.array, float): time evolution of RMSD with respect to zero array
    """    

    plt.plot(range(1, len(rmsdList) + 1), rmsdList)
    plt.xlabel('Frame')
    plt.ylabel('RMSD (Colvars Unit)')
    plt.show()

def saveConvergence(rmsdList, filePath):
    """save the PMF RMSD convergence data to a text file

    Args:
        rmsdList (list or 1D np.array, float): time evolution of RMSD with respect to zero array
        filePath (str): path to save the data file
    """    

    frames = np.arange(1, len(rmsdList) + 1)
    data = np.column_stack([frames, rmsdList])
    header = 'Frame\tRMSD(Colvars_Unit)'
    np.savetxt(filePath, data, fmt='%g', header=header, delimiter='\t')

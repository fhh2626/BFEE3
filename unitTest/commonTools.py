import os
from itertools import zip_longest

def checkExistence(files):
    """check the existence of a series of files,
       print unexisted files

    Args:
        files (str): path of files
    """
    exist = True
    for name in files:
        if not os.path.exists(name):
            print(f'Error! {name} does not exist!')
            exist = False
    print('File existence check finished!')
    return exist
    
def compareTwoFiles(refFile, targetFile):
    """Compare files line by line, ignoring surrounding whitespace.

    Args:
        refFile (str): path of reference file
        targetFile (str): path of target file
        
    Returns:
        bool: whether the two files are the same
    """
    
    with open(refFile) as ref, open(targetFile) as target:
        return all(a is not None and b is not None and a.strip() == b.strip()
                   for a, b in zip_longest(ref, target))
    
def checkAllFiles(refPath, targetPath, files):
    """check the existence of all the generated files, compare them with the references one by one,
       print all the differences

    Args:
        refPath (str): path of reference folder'
        targetPath (str): path of target folder'
        files (str): files to compare, relative to '{targetPath}/BFEE' and '{refPath}'
    """
    
    pairs = [(f'{refPath}/{name}', f'{targetPath}/BFEE/{name}') for name in files]
    missing = [path for pair in pairs for path in pair if not os.path.isfile(path)]
    if missing:
        raise AssertionError(f'Missing files: {missing}')
    different = [pair for pair in pairs if not compareTwoFiles(*pair)]
    if different:
        raise AssertionError(f'Files differ: {different}')
    print(f'Checking finished!')

import ctypes
from datetime import datetime

from .bam import bam


def main(parameters):
    encodedBamFiles = list()
    encodedIndexFiles = list()
    for i in parameters.bam:
        encodedBamFiles.append(i.encode())
        encodedIndexFiles.append(f'{i}.index'.encode())
    n = len(parameters.bam)
    bam.bamIndexCreate((ctypes.c_char_p * n)(*encodedBamFiles), (ctypes.c_char_p * n)(*encodedIndexFiles), ctypes.c_size_t(n), ctypes.c_size_t(parameters.threads))
    print(f'{datetime.now().strftime("%Y-%m-%d %H:%M:%S")} Finished', flush = True)
    return None

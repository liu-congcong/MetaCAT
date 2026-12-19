import ctypes
import os

from .bam import bam


def main(parameters):
    encodedBamFiles = list()
    encodedIndexFiles = list()
    for i in parameters.bam:
        encodedBamFiles.append(i.encode())
        encodedIndexFiles.append(f'{i}.index'.encode())
    n = len(parameters.bam)
    bam.bamIndexCreate((ctypes.c_char_p * n)(*encodedBamFiles), (ctypes.c_char_p * n)(*encodedIndexFiles), ctypes.c_size_t(n), ctypes.c_size_t(parameters.threads_index))
    bamIndices = bam.bamIndexRead((ctypes.c_char_p * n)(*encodedIndexFiles), ctypes.c_size_t(n), ctypes.c_size_t(parameters.threads_index))
    bam.bamCoverageMVCompute((ctypes.c_char_p * n)(*encodedBamFiles), ctypes.c_size_t(n), bamIndices, parameters.output.encode(), ctypes.c_int(1), ctypes.c_uint8(parameters.mapq), ctypes.c_double(parameters.identity), ctypes.c_uint32(parameters.trim), ctypes.c_size_t(parameters.threads_count))
    bam.bamIndexFree(bamIndices, ctypes.c_size_t(n))
    if parameters.no_index:
        for i in parameters.bam:
            os.remove(i + '.index')
    return None

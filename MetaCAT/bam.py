import ctypes
from gzip import GzipFile
from math import ceil
from struct import Struct

import numpy

from .c import findLibrary


class BAM(ctypes.Structure):
    _fields_ = [
        ('bamFile', ctypes.c_char_p),
        ('indexFile', ctypes.c_char_p),
        ('n', ctypes.c_uint32),
        ('sequences', ctypes.POINTER(ctypes.c_char_p)),
        ('lengths', ctypes.POINTER(ctypes.c_uint32)),
        ('fileOffsets', ctypes.POINTER(ctypes.c_uint64)),
        ('dataOffsets', ctypes.POINTER(ctypes.c_uint64)),
        ('dataSizes', ctypes.POINTER(ctypes.c_uint64))
    ]

bam = ctypes.cdll.LoadLibrary(findLibrary('bam'))

bam.bamIndexCreate.argtypes = [ctypes.POINTER(ctypes.c_char_p), ctypes.POINTER(ctypes.c_char_p), ctypes.c_size_t, ctypes.c_size_t]
bam.bamIndexCreate.restype = ctypes.c_int

bam.bamAbundanceCompute.argtypes = [ctypes.POINTER(ctypes.c_char_p), ctypes.c_size_t, ctypes.POINTER(BAM), ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_double, ctypes.c_uint, ctypes.c_uint8, ctypes.c_double, ctypes.c_uint32, ctypes.c_size_t]
bam.bamAbundanceCompute.restype = ctypes.c_int

bam.bamCoverageMVCompute.argtypes = [ctypes.POINTER(ctypes.c_char_p), ctypes.c_size_t, ctypes.POINTER(BAM), ctypes.c_char_p, ctypes.c_int, ctypes.c_uint8, ctypes.c_double, ctypes.c_uint32, ctypes.c_size_t]
bam.bamCoverageMVCompute.restype = ctypes.c_int

bam.bamIndexRead.argtypes = [ctypes.POINTER(ctypes.c_char_p), ctypes.c_size_t, ctypes.c_size_t]
bam.bamIndexRead.restype = ctypes.POINTER(BAM)

bam.bamIndexFree.argtypes = [ctypes.POINTER(BAM), ctypes.c_size_t]
bam.bamIndexFree.restype = ctypes.c_int

invalidFlag = 0x4 + 0x100 + 0x200 + 0x400
mapping = numpy.array([4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4], dtype = numpy.uint8)

struct1c1i = Struct('<ci')
struct1i = Struct('<i')
struct1I = Struct('<I')
struct2i2B2x2H1i = Struct('<2i2B2x2Hi')
struct3c = Struct('<3c')
structHash = {
    b'A': (0, Struct('<c'), 1), b'B': (2, None, None)     ,
    b'c': (0, Struct('<b'), 1), b'C': (0, Struct('<B'), 1),
    b'f': (0, Struct('<f'), 4), b'H': (1, None, None)     ,
    b'i': (0, struct1i, 4)    , b'I': (0, struct1I, 4)    ,
    b's': (0, Struct('<h'), 2), b'S': (0, Struct('<H'), 2),
    b'Z': (1, None, None)     ,
}


def decodeValue(valueType, alignment, offset, skip = True):
    value = 0
    valueType, typeStruct, deltaOffset = structHash[valueType]
    if valueType == 0: # AcCfiIsS #
        if not skip:
            value = typeStruct.unpack_from(alignment, offset = offset)[0]
        offset += deltaOffset
    elif valueType == 1: # HZ #
        offset = alignment.index(b'\0', offset) + 1
    else: # B #
        subValueType, count = struct1c1i.unpack_from(alignment, offset = offset)
        offset += 5 + structHash[subValueType][2] * count
    return (offset, value)


def readAlignment(file, fileOffset, dataOffset, dataSize):
    openFile = open(file, 'rb')
    openFile.seek(fileOffset, 0)
    gzipFile = GzipFile(fileobj = openFile, mode = 'rb')
    gzipFile.read(dataOffset)
    while dataSize:
        n = struct1i.unpack(gzipFile.read(4))[0]
        alignment = gzipFile.read(n)
        yield (alignment, n)
        dataSize -= 4 + n
    gzipFile.close()
    openFile.close()
    return None


def readNM(alignment, alignmentSize, offset):
    nm = -1
    while offset < alignmentSize: # optional fields #
        tagA, tagB, valueType = struct3c.unpack_from(alignment, offset = offset)
        offset += 3
        if tagA == b'N' and tagB == b'M':
            offset, nm = decodeValue(valueType, alignment, offset, skip = False)
            break
        else:
            offset = decodeValue(valueType, alignment, offset)[0]
    return nm


def decodeRead(file, fileOffset, dataOffset, dataSize, minMAPQ, minIdentity):
    ungappedRegions = list()
    for alignment, alignmentSize in readAlignment(file, fileOffset, dataOffset, dataSize):
        _, referencePosition, readIDLength, mapq, nCigars, flag, readLength = struct2i2B2x2H1i.unpack_from(alignment)
        if (flag & invalidFlag == 0) and (mapq >= minMAPQ) and nCigars:
            offset = 32 + readIDLength # 32 + readIDLength #
            cigarOffset = 4 * nCigars
            read = alignment[offset + cigarOffset : offset + cigarOffset + ceil(readLength * 0.5)]
            readPosition = 0
            cigar07 = 0
            cigar128 = 0
            for cigar in struct1I.iter_unpack(alignment[offset : offset + cigarOffset]):
                operations = cigar[0] >> 4
                operation = cigar[0] & 0x0F # MIDNSHP=X #
                if operation in {0, 7}: # =M #
                    ungappedRegions.append((referencePosition, referencePosition + operations, readPosition, readPosition + operations))
                    referencePosition += operations
                    readPosition += operations
                    cigar07 += operations
                elif operation == 1: # I #
                    readPosition += operations
                    cigar128 += operations
                elif operation == 2: # D #
                    referencePosition += operations
                    cigar128 += operations
                elif operation == 3: # N #
                    referencePosition += operations
                elif operation == 4: # S #
                    readPosition += operations
                elif operation == 8: # X #
                    ungappedRegions.append((referencePosition, referencePosition + operations, readPosition, readPosition + operations))
                    referencePosition += operations
                    readPosition += operations
                    cigar128 += operations
            offset += cigarOffset + ceil(readLength * 0.5) + readLength # cigar + seq + qual #
            nm = readNM(alignment, alignmentSize, offset)
            if nm > -1:
                if cigar07 + cigar128 - nm >= (cigar07 + cigar128) * minIdentity:
                    read = numpy.asarray(list(read), dtype = numpy.uint8)[ : , None]
                    yield (mapping[numpy.hstack((read >> 4, read & 0x0F), dtype = numpy.uint8).flatten()], ungappedRegions)
            else:
                if cigar07 >= (cigar07 + cigar128) * minIdentity:
                    read = numpy.asarray(list(read), dtype = numpy.uint8)[ : , None]
                    yield (mapping[numpy.hstack((read >> 4, read & 0x0F), dtype = numpy.uint8).flatten()], ungappedRegions)
            ungappedRegions.clear()
    return None

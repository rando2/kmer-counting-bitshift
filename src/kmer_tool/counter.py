import math

# Define base-to-int mapping and vice versa -- global variables
encoding = {"A": 0, "C": 1, "G": 2, "T": 3}
decoding = {v: k for k, v in encoding.items()}


def find_shift(i: int) -> int:
    """
    We store earlier bases in the most significant bits of each byte,
    following big-endian encoding.

    Each byte contains four 2-bit nucleotide slots.

    This function returns the number of bits to shift a base to place
    it in its designated slot within the byte.

    i:  is the index of the base in the original DNA sequence.
    """
    shifts = [6, 4, 2, 0]
    base_position_in_byte = i % 4
    return shifts[base_position_in_byte]

def encode_base(base: str, encoding: dict[str, int]) -> int:
    """Encode a string representation of a base into decimal."""
    return encoding[base]

def pack_dna(text)-> bytearray:
    """Encode the DNA string as a packed bitwise representation"""
    # Allocate enough bytes to store all bases,
    # with four bases per byte. Round up if necessary.
    packed = bytearray(math.ceil(len(text) / 4))

    for i, base in enumerate(text):
        # Determine which byte will store this base
        byte_index = i // 4

        # Encode the base as an integer representable in 2 bits
        encoded_base = encode_base(base, encoding)

        # Determine how many bits to shift the encoded base
        shift = find_shift(i)

        # Move the encoded base into its designated position,
        # leaving zeros everywhere else
        shifted_base = encoded_base << shift

        # Use bitwise OR to insert the encoded base while
        # preserving all previously encoded bases in this byte
        packed[byte_index] = packed[byte_index] | shifted_base

    return packed

def get_first_kmer(buffer: memoryview, bits_per_kmer: int, i: int) -> int:

    # How many bytes to retrieve based on the bits?
    nbytes = math.ceil(bits_per_kmer / 8)

    # Access the needed bytes from the buffer
    chunk = int.from_bytes(buffer[i:nbytes], "big")

    # How many extra bits follow our kmer?
    shift = 8 * nbytes - (nbytes / 2)

    # Remove the bits following our kmer
    chunk = chunk >> shift

    return chunk


def decode_kmer(kmer: int, k: int, decoding: dict[int, str]) -> str:
    """Decode a bitwise representation of a k-mer into DNA."""
    bases = []

    for _ in range(k): #the `_` lets us say "repeat this operation k times, but I don't need to access the iteration #."
        # Retain only the rightmost two bits
        encoded_base = kmer & 0b11

        # Translate the integer into a nucleotide
        bases.append(decoding[encoded_base])

        # Discard the two bits we just decoded
        kmer = kmer >> 2

    # We decoded from right to left, so reverse the sequence
    return "".join(reversed(bases))

def count_kmers(text: str, k: int) -> dict[str, int]:
    """Count overlapping, case-sensitive k-mers in uppercase DNA text.

    Return only observed k-mers with positive integer counts. Return an empty
    dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T input.
    Reverse complements are counted separately.
    """


    # Encode the sequence bit-wise and use memoryview to expose the C-level buffer interface
    buffer = memoryview(pack_dna(text))

    # For a given k, we need a minimum of ceil(k / 4)
    # bytes to represent a k-mer, so we will need to extract
    # that number of bytes to start
    nbytes = (k + 3) // 4


    # Once the start of the sliding window moves beyond
    # a byte, we no longer need to retain that byte.

    last_kmer = get_first_kmer(buffer, k * 2)
    kmers = [last_kmer]

    i = 1
    while i < len(buffer) - k + 1:
        next_base = int.from_bytes(buffer[i:nbytes], "big")


    # for i in range(0, len(text) - k + 1):
    #     kmers.append(get_kmer(buffer, i, k))
    #
    # counts = [0] * 2**(2*k)
    # for kmer in kmers:
    #     counts[kmer] +=1
    #
    # # Decode and return counts
    # result = {}
    #
    # # The index of each counter is the encoded k-mer
    # for encoded_kmer, count in enumerate(counts):
    #     # Only decode k-mers that were actually observed
    #     if count > 0:
    #         decoded_kmer = decode_kmer(encoded_kmer, k)
    #         result[decoded_kmer] = count
    #
    # return result



count_kmers("ACGT", 3)
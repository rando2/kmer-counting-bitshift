import math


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

def encode_base(base: str):
    """Encode a string representation of a base into decimal."""
    encoding = {"A": 0, "C": 1, "G": 2, "T": 3}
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
        encoded_base = encode_base(base)

        # Determine how many bits to shift the encoded base
        shift = find_shift(i)

        # Move the encoded base into its designated position,
        # leaving zeros everywhere else
        shifted_base = encoded_base << shift

        # Use bitwise OR to insert the encoded base while
        # preserving all previously encoded bases in this byte
        packed[byte_index] = packed[byte_index] | shifted_base

    return packed

def get_kmer(buffer, i, k):
    # Which byte does this kmer start in?
    byte_index = i // 4

    # Where in the byte does the kmer start?
    offset = i % 4

    # How many bits per kmer?
    bits_per_kmer = k * 2

    # Each base occupies 2 bits, and we must include any bits
    # that precede our k-mer in the first byte, since we can
    # only retrieve whole bytes from the buffer.
    bits_needed = bits_per_kmer + offset * 2

    # How many bytes to retrieve based on the bits?
    nbytes = math.ceil(bits_needed / 8)

    # Access the needed bytes from the buffer
    chunk = int.from_bytes(
        buffer[byte_index:byte_index + nbytes],
        "big" # this is the encoding (big-endian)
    )

    # How many extra bits follow our kmer?
    # (bits_needed includes the ones preceding)
    shift = 8 * nbytes - bits_needed

    # Remove the bits following our kmer
    chunk = chunk >> shift

    # Shift a single 1 to the left by the number of bits
    # required to represent a k-mer.
    mask = 1 << bits_per_kmer

    # Create a mask with exactly 2*k consecutive 1s from the right
    mask = mask - 1

    # Zero out any preceding bits that we don't want
    kmer = chunk & mask

    return kmer

def decode_kmer(kmer: int, k: int) -> str:
    """Decode a bitwise representation of a k-mer into DNA."""
    decoding = {0: "A", 1: "C", 2: "G", 3: "T"}
    bases = []

    for _ in range(k): #the _ lets us say "repeat this operation k times, but I need to access which iteration we're on."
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

    kmers = []
    for i in range(0, len(text) - k + 1):
        kmers.append(get_kmer(buffer, i, k))

    counts = [0] * 2**(2*k)
    for kmer in kmers:
        counts[kmer] +=1

    # Decode and return counts
    result = {}

    # The index of each counter is the encoded k-mer
    for encoded_kmer, count in enumerate(counts):
        # Only decode k-mers that were actually observed
        if count > 0:
            decoded_kmer = decode_kmer(encoded_kmer, k)
            result[decoded_kmer] = count

    return result




import math

# Define global variables to convert DNA <--> int and decode 2-bit encoding
encoding = {"A": 0, "C": 1, "G": 2, "T": 3}
decoding = {v: k for k, v in encoding.items()}
shifts = [6, 4, 2, 0]

def find_shift(i: int) -> int:
    """
    We store earlier bases in the most significant bits of each byte,
    following big-endian encoding.

    Each byte contains four 2-bit nucleotide slots.

    This function returns the number of bits to shift a base to place
    it in its designated slot within the byte.

    i:  is the index of the base in the original DNA sequence.
    """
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

def get_chunk(buffer: memoryview, start: int, nbytes: int) -> memoryview:
    # Access the needed bytes from the buffer
    return buffer[start:start + nbytes]

def get_kmers(chunk: memoryview, bits_per_kmer: int, start: int) -> list[int]:

    bits_in_chunk = chunk.nbytes * 8
    chunk_int = int.from_bytes(chunk, "big")

    # Create a mask that is 100000 (1 digit longer than kmer) and then subtract one to get 011111
    mask = (1 << bits_per_kmer) - 1

    # Generate k-mers
    kmers = []
    for i in range(start, bits_in_chunk - bits_per_kmer + 1, 2):
        # Identify the bits following the k-mer
        shift = bits_in_chunk - bits_per_kmer - i

        # Remove bits following and preceding the k-mer
        kmer = (chunk_int >> shift) & mask

        kmers.append(kmer)

    return kmers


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

def convert_to_dict(counts: list[int], k: int) -> dict[str, int]:
    """Convert direct access storage to dictionary using the index to
    find the associated k-mer. This conversion will slow down the analysis
    so may be removable when optimizing depending on the pipeline"""
    ct_dict = {}
    for i, count in enumerate(counts):
        if count > 0:
            decoded = decode_kmer(i, k, decoding)
            ct_dict[decoded] = count

    return ct_dict

def count_kmers(text: str, k: int) -> dict[str, int]:
    """Count overlapping, case-sensitive k-mers in uppercase DNA text.

    Return only observed k-mers with positive integer counts. Return an empty
    dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T input.
    Reverse complements are counted separately.
    """

    # Create an empty array where we can store counts with direct indexing
    # Note: this direct indexing approach may cause memory issues at large k
    counts = [0] * 2 ** (2 * k)

    if k > len(text):
        return convert_to_dict(counts, k)

    # Encode the sequence bit-wise and use memoryview to expose the C-level buffer interface
    buffer = memoryview(pack_dna(text))

    # For a given k, we need a minimum of ceil(k / 4)
    # bytes to represent a k-mer, so we will need to extract
    # that number of bytes to start
    nbytes = (k + 3) // 4
    chunk = get_chunk(buffer, 0, nbytes)

    # Create a mask containing 2*k consecutive 1s
    mask = (1 << k * 2) - 1

    # Determine how many bits in the final byte are padding
    padding_bits = ((-len(text)) % 4) * 2

    # Check whether the initial chunk contains the entire sequence
    if nbytes < buffer.nbytes:

        # Get kmers from the first chunk & count
        kmers = get_kmers(chunk, k*2, 0)
        for kmer in kmers:
            counts[kmer] += 1

        kmer = kmers[-1]

        # Read the rest of the sequence one byte at a time
        # (excluding the last byte, which may contain padding)
        for next_byte in buffer[nbytes:-1]:

            # Append four new nucleotides
            chunk = (kmer << 8) | next_byte

            # Extract the four newly available k-mers
            for shift in (6, 4, 2, 0):
                kmer = (chunk >> shift) & mask
                counts[kmer] += 1

        # Handle last byte
        next_byte = buffer[-1]

        # Append four new nucleotides
        chunk = (kmer << 8) | next_byte

        # The first new k-mer includes only one base from the new byte
        first_shift = 6

    else:
        # The initial chunk is also the final chunk
        # Determine how many bits follow the first k-mer
        first_shift = chunk.nbytes * 8 - k * 2

        # Convert the memoryview to an integer for bitwise operations
        chunk = int.from_bytes(chunk, "big")

    # Handles padding at the end (for last chunk)
    for shift in range(first_shift, padding_bits - 1, -2):
        kmer = (chunk >> shift) & mask
        counts[kmer] += 1

    # Optional test (will slow down runtime)
    #assert sum(counts) == max(0, len(text) - k + 1)

    # Optional print statement for testing / developing
    # for i, count in enumerate(counts):
    #     if count > 0:
    #         print(i, decode_kmer(i, k, decoding), count)

    return convert_to_dict(counts, k)

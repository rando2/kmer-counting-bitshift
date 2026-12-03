def create_kmers(text: str, k: int) -> list[str]:

    # Check if this is a valid task
    if len(text) < k:
        return []

    i = 0
    kmers = []
    while i < len(text) - k + 1:
        kmers.append(text[i:i + k])
        i += 1
    return kmers

def count_pattern(text: str, p: str) -> int:
    """Use the book's scanning algorithm to count how often
    a pattern (p) appears in a sequence (text)"""

    # Check if we can attempt to count
    if len(text) == 0 or len(p) == 0 or len(text) < len(p):
        return 0

    i = 0
    count = 0
    while i < len(text) - len(p) + 1:
        if text[i:i + len(p)] == p:
            count += 1
        i += 1
    return count

def count_kmers(text: str, k: int) -> dict[str, int]:
    """Count overlapping, case-sensitive k-mers in uppercase DNA text.

    Return only observed k-mers with positive integer counts. Return an empty
    dictionary if k exceeds len(text). The CLI guarantees k >= 1 and A/C/G/T input.
    Reverse complements are counted separately.
    """
    kmers = create_kmers(text, k)
    counts = {}
    if len(kmers) > 0:
        for kmer in kmers:
            counts[kmer] = count_pattern(text, kmer)
    return counts

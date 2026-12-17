
def needleman_wunsch(seq1, seq2, match=2, mismatch=-1, gap=-2):
    """
    Needleman-Wunsch global sequence alignment.
    Uses linear gap penalty.
    """

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    score_matrix = [[0] * cols for _ in range(rows)]

    # Initialize first column and first row
    for i in range(1, rows):
        score_matrix[i][0] = i * gap

    for j in range(1, cols):
        score_matrix[0][j] = j * gap

    # Fill scoring matrix
    for i in range(1, rows):
        for j in range(1, cols):

            if seq1[i - 1] == seq2[j - 1]:
                diagonal = score_matrix[i - 1][j - 1] + match
            else:
                diagonal = score_matrix[i - 1][j - 1] + mismatch

            up = score_matrix[i - 1][j] + gap
            left = score_matrix[i][j - 1] + gap

            score_matrix[i][j] = max(
                diagonal,
                up,
                left
            )

    # Traceback from bottom-right corner
    aligned1 = []
    aligned2 = []

    i = len(seq1)
    j = len(seq2)

    while i > 0 or j > 0:

        current = score_matrix[i][j]

        if (
            i > 0 and j > 0
            and current == score_matrix[i - 1][j - 1] + (
                match if seq1[i - 1] == seq2[j - 1]
                else mismatch
            )
        ):
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1

        elif (
            i > 0
            and current == score_matrix[i - 1][j] + gap
        ):
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1

        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    aligned1.reverse()
    aligned2.reverse()

    return {
        "score": score_matrix[len(seq1)][len(seq2)],
        "aligned_seq1": "".join(aligned1),
        "aligned_seq2": "".join(aligned2),
        "start_seq1": 0,
        "end_seq1": len(seq1),
        "start_seq2": 0,
        "end_seq2": len(seq2)
    }

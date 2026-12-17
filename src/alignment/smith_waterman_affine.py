
def smith_waterman_affine(
    seq1,
    seq2,
    match=2,
    mismatch=-1,
    gap_open=-3,
    gap_extend=-1
):
    """
    Smith-Waterman local alignment with affine gap penalties.

    Gap cost:
        gap_open + (k - 1) * gap_extend

    Uses three dynamic programming matrices:
        H: best local alignment score
        E: gap in sequence 2 (vertical move)
        F: gap in sequence 1 (horizontal move)
    """

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    NEG_INF = float("-inf")

    H = [[0] * cols for _ in range(rows)]
    E = [[NEG_INF] * cols for _ in range(rows)]
    F = [[NEG_INF] * cols for _ in range(rows)]

    # Traceback directions:
    # H: 0 = stop, 1 = diagonal, 2 = E, 3 = F
    trace_H = [[0] * cols for _ in range(rows)]

    # E: 1 = open from H, 2 = extend E
    trace_E = [[0] * cols for _ in range(rows)]

    # F: 1 = open from H, 2 = extend F
    trace_F = [[0] * cols for _ in range(rows)]

    max_score = 0
    max_pos = (0, 0)

    max_state = "H"

    # Fill matrices
    for i in range(1, rows):
        for j in range(1, cols):

            # Vertical gap
            open_E = H[i - 1][j] + gap_open
            extend_E = E[i - 1][j] + gap_extend

            if open_E >= extend_E:
                E[i][j] = open_E
                trace_E[i][j] = 1
            else:
                E[i][j] = extend_E
                trace_E[i][j] = 2

            # Horizontal gap
            open_F = H[i][j - 1] + gap_open
            extend_F = F[i][j - 1] + gap_extend

            if open_F >= extend_F:
                F[i][j] = open_F
                trace_F[i][j] = 1
            else:
                F[i][j] = extend_F
                trace_F[i][j] = 2

            # Match or mismatch
            if seq1[i - 1] == seq2[j - 1]:
                substitution = match
            else:
                substitution = mismatch

            diagonal = H[i - 1][j - 1] + substitution

            best_score = max(
                0,
                diagonal,
                E[i][j],
                F[i][j]
            )

            H[i][j] = best_score

            if best_score == 0:
                trace_H[i][j] = 0
            elif best_score == diagonal:
                trace_H[i][j] = 1
            elif best_score == E[i][j]:
                trace_H[i][j] = 2
            else:
                trace_H[i][j] = 3

            if best_score > max_score:
                max_score = best_score
                max_pos = (i, j)
                max_state = "H"

    # Traceback
    aligned1 = []
    aligned2 = []

    i, j = max_pos
    state = max_state

    while True:

        if state == "H":

            if H[i][j] == 0:
                break

            direction = trace_H[i][j]

            if direction == 1:
                aligned1.append(seq1[i - 1])
                aligned2.append(seq2[j - 1])
                i -= 1
                j -= 1

            elif direction == 2:
                state = "E"

            elif direction == 3:
                state = "F"

            else:
                break

        elif state == "E":

            direction = trace_E[i][j]

            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1

            if direction == 1:
                state = "H"
            else:
                state = "E"

        elif state == "F":

            direction = trace_F[i][j]

            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

            if direction == 1:
                state = "H"
            else:
                state = "F"

    aligned1.reverse()
    aligned2.reverse()

    return {
        "score": max_score,
        "aligned_seq1": "".join(aligned1),
        "aligned_seq2": "".join(aligned2),
        "start_seq1": i,
        "end_seq1": max_pos[0],
        "start_seq2": j,
        "end_seq2": max_pos[1]
    }


def smith_waterman(seq1, seq2, match=2, mismatch=-1, gap=-2):
    """
    Smith-Waterman local sequence alignment.
    Uses linear gap penalty.
    """

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    # 建立動態規劃矩陣
    score_matrix = [[0] * cols for _ in range(rows)]

    max_score = 0
    max_pos = (0, 0)

    # 填入矩陣
    for i in range(1, rows):
        for j in range(1, cols):

            if seq1[i - 1] == seq2[j - 1]:
                diagonal = score_matrix[i - 1][j - 1] + match
            else:
                diagonal = score_matrix[i - 1][j - 1] + mismatch

            up = score_matrix[i - 1][j] + gap
            left = score_matrix[i][j - 1] + gap

            score = max(0, diagonal, up, left)

            score_matrix[i][j] = score

            if score > max_score:
                max_score = score
                max_pos = (i, j)

    # Traceback：從最高分的位置開始回溯
    aligned1 = []
    aligned2 = []

    i, j = max_pos

    while i > 0 and j > 0 and score_matrix[i][j] > 0:

        current = score_matrix[i][j]

        if current == score_matrix[i - 1][j - 1] + (
            match if seq1[i - 1] == seq2[j - 1] else mismatch
        ):
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1

        elif current == score_matrix[i - 1][j] + gap:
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
        "score": max_score,
        "aligned_seq1": "".join(aligned1),
        "aligned_seq2": "".join(aligned2),
        "start_seq1": i,
        "end_seq1": max_pos[0],
        "start_seq2": j,
        "end_seq2": max_pos[1]
    }

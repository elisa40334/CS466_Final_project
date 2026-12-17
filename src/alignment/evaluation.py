
def alignment_to_pairs(aligned_seq1, aligned_seq2,
                       start_seq1=0, start_seq2=0):
    """
    Convert an alignment into a set of residue pairs.

    Coordinates are zero-based positions in the original
    ungapped sequences.
    """

    pairs = set()

    pos1 = start_seq1
    pos2 = start_seq2

    if len(aligned_seq1) != len(aligned_seq2):
        raise ValueError("Aligned sequences must have equal lengths.")

    for char1, char2 in zip(aligned_seq1, aligned_seq2):

        if char1 != "-" and char2 != "-":
            pairs.add((pos1, pos2))

        if char1 != "-":
            pos1 += 1

        if char2 != "-":
            pos2 += 1

    return pairs


def calculate_metrics(predicted_pairs, true_pairs):
    """
    Calculate precision, recall, and F1-score.
    """

    true_positive = len(predicted_pairs & true_pairs)
    false_positive = len(predicted_pairs - true_pairs)
    false_negative = len(true_pairs - predicted_pairs)

    precision = (
        true_positive / (true_positive + false_positive)
        if true_positive + false_positive > 0 else 0
    )

    recall = (
        true_positive / (true_positive + false_negative)
        if true_positive + false_negative > 0 else 0
    )

    f1 = (
        2 * precision * recall / (precision + recall)
        if precision + recall > 0 else 0
    )

    return {
        "true_positive": true_positive,
        "false_positive": false_positive,
        "false_negative": false_negative,
        "precision": precision,
        "recall": recall,
        "f1": f1
    }

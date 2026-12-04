from math import *

windows = ["AA", "AT", "AC", "AG", "TA", "TT", "TC", "TG", "CA", "CT", "CC", "CG", "GA", "GT", "GC", "GG"]


def slide(window, sequence):
    count = 0
    for i in range(len(sequence) - 1):
        if sequence[i] == window[0] and sequence[i + 1] == window[1]:
            count = count + 1

    return count


def count(sequence):
    counts = [0, 0, 0, 0]
    for i in range(len(sequence) - 1):
        match sequence[i]:
            case 'A':
                counts[0] += 1
            case 'T':
                counts[1] += 1
            case 'C':
                counts[2] += 1
            case 'G':
                counts[3] += 1
    return counts


def compute_matrix(sequence):
    i = 0
    matrix = []
    aux = []
    for window in windows:
        aux.append(slide(window, sequence))
        i += 1
        if i % 4 == 0:
            i = 0
            matrix.append(aux)
            aux = []
    vect = count(sequence)
    for i in range(4):
        for j in range(4):
            matrix[i][j] = (matrix[i][j]) / (vect[i])

    return matrix


s0 = "ACGTATCGATTCGATATCATACACGTAT"
s1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCC"

# print(compute_matrix(s0))
# print(compute_matrix(s1))

m1 = compute_matrix(s0)
m2 = compute_matrix(s1)


def compute_llm(sequence1, sequence2):
    matrix = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
    for i in range(4):
        for j in range(4):
            if sequence2[i][j] == sequence1[i][j]:
                matrix[i][j] = 0
            else:
                matrix[i][j] = log2((sequence1[i][j] + 0.1) / (sequence2[i][j] + 0.4))
    return matrix


print(compute_llm(m1, m2))

# Exercises
S1 = "AGCTAAGATC"
S2 = "CGCTACAACTGGTAC"

T = "CATGCTAATCCGTACTGTAACAC"

print("\n\n\n\n")
print(compute_matrix(S1))

print("\n")
print(compute_matrix(S2))
import numpy as np
import matplotlib.pyplot as plt
S="AABCAAAEABBCAEAECDACCBCACCADECABBBCE"

def map_letter(l):
    match(l):
        case "A": return 0
        case "B": return 1
        case "C": return 2
        case "D": return 3
        case "E": return 4
        
matrix=[[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0],[0,0,0,0,0]]

        
for i in range(len(S)-1):
    matrix[map_letter(S[i])][map_letter(S[i+1])]+=1

def sum_row(mat,i):
    sum=0
    for j in range(5):
        sum+=mat[i][j]
    return sum

for i in range(5):
    row= sum_row(matrix,i)
    for j in range(5):
        matrix[i][j]/=row   
        
np_matrix=np.matrix(matrix)

print(np_matrix)

vect=np.matrix([1,0,0,0,0])
list_vect=[]
for i in range(10):
    list_vect.append(vect*np.linalg.matrix_power(np_matrix,i))
    
print(list_vect)
x_vals=np.arange(0,10,1)
vectors=np.asarray(list_vect).reshape(10,5)
for j in range(5):
    plt.scatter(x_vals,vectors[:,j],label=f"State {j}")
plt.legend()
plt.show()
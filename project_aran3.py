# 3Η ΑΣΚΗΣΗ



# ΕΡΩΤΗΜΑ ΝΟ1



import math
import numpy as np

print("         1ο ΕΡΩΤΗΜΑ:")
def palu(A):
    
    n=len(A) # μεγεθος πίνακα
    P = np.eye(n) # δημιουργεια μοναδιαιου πίνακα
    L = np.eye(n) 
    U = A.astype(float) # δημιούργησε ένα πίνακα U με τα ιδια στοιχεια με τον A.

    for i in range(n-1):

        pivot = i # υποθέτω το πιο μεγαλο pivot βρισκετε τερμα πανω για τη 1η στηλη
        valuePivot = abs(U[i, i])

        for j in range(i+1, n):
            if abs(U[j,i]) >  valuePivot: #αν υπαρχει μεγαλυτερο pivot απο την αρχικη μας υπόθεση
                valuePivot = abs(U[j,i]) # το θετω = με το μεγαλύτερο pivot
                pivot = j;

        
        if pivot != i:
            
            temp = U[i].copy() # αλλαξε θεση τις γραμμες ετσι ωστε το pivot να ειναι τερμα πανω
            U[i] = U[pivot]
            U[pivot] = temp

            temp2 = P[i].copy() # πρεπει να αλλάξω και το πινακα P αντιστοίχως
            P[i] = P[pivot]
            P[pivot] = temp2

        # θελω τωρα να μηδενίσω όλα τα στοιχεία κάτω απο το pivot

        for j in range(i+1, n):
            L[j, i] = U[j, i] / U[i, i]
            U[j, i:] = U[j, i:] - L[j,i]*U[i,i:]
            
    return P, L, U            


def complete_palu(P, L, U, b):

    n=len(b)

    Pb = np.zeros(n)
    y = np.zeros(n)
    x = np.zeros(n)

    for i in range (n): # πρεπει πρωτα να βρω το Pb = P*b
        for j in range(n):
            Pb[i] += P[i,j]*b[j] # πολ/ζω το πινακα P με το b

    # LU*x = Pb το οποιο δεν λυνετε ευκολα αρα λεω
    # Ly = Pb και μετα θα λυσω  y=Ux
    
    for i in range (n): # πρεπει να βρω το L*y το οποι θα ισουται με το P*b 
        y[i] = Pb[i]
        for j in range(i):
            y[i] -= L[i,j] * y[j]

    # λυνω y=Ux
    
    for i in range(n-1, -1 ,-1): # ξεκιναω απο τη τελευαια εξισωση αφου ο U ειναι ανω τριγωνικος
        x[i]=y[i]
        for j in range(i+1, n):
            x[i] -= U[i,j] * x[j]
        x[i] /= U[i,i]

    return x

print()
print("πίνακας Α δίνετε απο εμένα: ")

A = np.array([
    [0, 1, 1],
    [2, 2, 1],
    [2, 1, 2] ])

print("A =\n", A)
print()

P, L, U = palu(A)

print("P =\n", P)
print()
print("L =\n", L)
print()
print("U =\n", U)
print()

b = np.array([3,5,6])
x= complete_palu(P, L, U, b)

print()
print("το διάνυσμα β δίνετε απο εμένα: ")
print("β =\n", b)

print("τελικο διάνυσμα x:")
print()
print("x =\n", x)



# ΕΡΩΤΗΜΑ ΝΟ2



print()
print()
print("         2ο ΕΡΩΤΗΜΑ:")
print()
print()
print()

def cholesky(A):
    n = len(A)
    L= np.zeros((n,n))

    for i in range (0, n):
        for j in range (0, i+1): #επανάληψη μέχρι τι διαγώνιο ποτε απο πάνω
            sum=0;
            if i==j: # οσο αφορα τα στοιχεια στη διαγωνιο
                for k in range(0,j):
                    sum+= L[j,k] * L[j,k]
                    
                L[j, j] = math.sqrt(A[j,j]-sum) # υπολογισμος διαγωνιου στοιχειου
            else:   # τωρα για όσο βρισκόμαστε κάτω απο τη διαγώνιο
                for k in range(0, j):
                    sum+= L[i, k] * L[j,k]
                    
                L[i,j] = (A[i, j] - sum) / L[j, j] # υπολογισμός στοιχείου κάτω απο τη διαγώνιο

    return L

A = np.array([
    [4, 2, 2],
    [2, 2, 1],
    [2, 1, 2] ])

L = cholesky(A)

print("A =\n", A)
print()

print("L =\n", L)
print()

print("L^T =\n", L.T)
print()

print("Οταν πολλαπλασιάσω τον L με τον αντίστροφο του θα πρέπει να βγεί ο Α")
print()
print("L * L^T =")
print(L @ L.T)
print()
print("ΙΣΧΥΕΙ")



# ΕΡΩΤΗΜΑ ΝΟ3



print()
print()
print("         3ο ΕΡΩΤΗΜΑ:")
print()
print()
print()

def gauss_seidel(n, maxEpanalipseis=10000, eps=1e-7):

    A = np.zeros((n,n))
    b = np.ones(n) #θέτω ολα τα στοιχεία = 1
    x = np.zeros(n)
    b[0]=3 #θετω το πρωτο στοιχείο = 3 οπως ζηταει η ασκηση
    b[n-1]=3 #και το τελευταιο

    for i in range(n): 
        for j in range(n):
            if i == j:
                A[i, j] = 5 # τα διαγώνια στοιχεια του πίνακα να ειναι = 5 όπως ζητάει η εκφώνηση
            
            elif i - j == 1: # τα στοιχεία κάτω και πάνω απο τη διαγώνιο = -2 αντιστοίχως
                A[i, j] = -2
            
            elif j-i == 1:
                A[i,j] = -2
            
            else:
                A[i, j] = 0 # ολα τα υπόλοιπα = 0

    
    for epanalipsi in range (maxEpanalipseis):
        xProig = x.copy() # κρατάω  τη προηγούμενη προσέγγιση της λύσης
    
        for i in range(n):
            sum1=0

            for j in range(0, i):
                sum1+= A[i,j]*x[j] # sum για τα στοιχεία αριστερά της διαγώνιου

            sum2=0

            for j in range(i+1, n):
                sum2+= A[i,j] * xProig[j] #sum για τα στοιχεία δεξιά της διαγώνιου

            x[i] = (b[i] -sum1 - sum2) / A[i,i] # ο τυπος gauss-seidel
 
        maxDiafora = 0
        for i in range (n):
            if abs(x[i] - xProig[i]) > maxDiafora: # υπολογίζω άπειρη νόρμα διαφοράς
                maxDiafora = abs(x[i] - xProig[i])

        if maxDiafora<eps: #ελέγχω εαν συγκλίνει με το σφάλμα eps
            print()
            for i in range(n):
                print(f"{x[i]:.5f}")
            print()
            return x


x = gauss_seidel(10)
print(x)

y=gauss_seidel(500)
print(y)




                
    

    

        

    
    
          
        
                         
    
                         
        

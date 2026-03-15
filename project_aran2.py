# 2Η ΑΣΚΗΣΗ
       
import math
import numpy as np
import matplotlib.pyplot as plt
import random

def g(x):
    result2 = 54*x**6 + 45*x**5 - 102*x**4 - 69*x**3 + 35*x**2 + 16*x - 4 #η συνάρτηση που δίνετε
    return result2

def dg(x):
    result2 = 324*x**5 + 225*x**4 - 408*x**3 - 207*x**2 + 70*x + 16 #η παράγωγος της συνάρτησης
    return result2

def ddg(x):
    result2 = 1620*x**4 + 900*x**3 - 1224*x**2 - 414*x + 70 #η 2η παράγωγος της συνάρτησης
    return result2

x = np.linspace(-2,2,450) # δημιουργεια γραφικης παραστασης στα ορια -2,2 φτιαχνωντας 450 σημεια 
y = g(x)

plt.plot(x,y,label="f(x)") # υπολογιζει τις τιμες
plt.title("ΓΡΑΦΙΚΗ ΠΑΡΑΣΤΑΣΗ")

plt.xlabel("ΑΞΟΝΑΣ Χ")
plt.ylabel("ΑΞΟΝΑΣ g(x)")

plt.grid()
plt.xlim(-3,3)
plt.ylim(-30,100)
plt.show()


print("                                  2Η ΑΣΚΗΣΗ")
print("                                ΠΡΩΤΟ ΕΡΩΤΗΜΑ:")
print()
print()


# ΚΑΝΩ ΤΟ (α) ΕΡΩΤΗΜΑ - ΤΡΟΠΟΠΟΙΗΜΕΝΗ NEWTON-RAPHSON



def tropopoihmenh_NewtonRaphson(x,maxEpanalipseis=1000,eps=1e-6):
    xn=x
    for i in range (maxEpanalipseis):
        if dg(xn) == 0 or g(xn) == 0: #απαγορευεται η διαιρεση με το 0
            return None,i+1
        
        xn1 = xn - (1) / ((dg(xn)/g(xn)) - 0.5 * (ddg(xn)/dg(xn)))  #εδω η εφαπτομενη τεμνει τον αξονα χ
        if abs(xn1 - xn) < eps: #αν η αλλαγη ειναι πολυ μικρη βρηκαμε τη ριζα
            return xn1,i+1
        
        xn=xn1 #προχωραμε στην επομενη επαναληψη με τη νεα προσεγγιση ριζας
        
    return xn,maxEpanalipseis

    

# ΚΑΝΩ ΤΟ (β) ΕΡΩΤΗΜΑ - ΤΡΟΠΟΠΟΙΗΜΕΝΗ ΔΙΧΟΤΟΜΗΣΗ



def tropopoihmenh_Dixotomhsh(a,b,maxEpanalipseis=1000,eps=1e-6):
    
    for i in range (maxEpanalipseis):
        trita1 = a + (b-a)/3 # το πιο κοντινό στο a
        trita2 = b - (b-a)/3 # το πιο κοντινό στο b
        
        if abs(g(trita1)) < abs(g(trita2)):
            trita = trita1
            
        else:
            trita = trita2
            
               
        if (abs(b-a) < 2*eps) or (abs(g(trita))<eps): # το διαστημα να ειναι σημειο ή το μεσο να ειναι ριζα
            return trita, i+1
        
        if (g(a) * g(trita) < 0): # Bolzano
            b = trita
            
        else:
            a = trita

    return trita, maxEpanalipseis



# ΚΑΝΩ ΤΟ (γ) ΕΡΩΤΗΜΑ - ΤΡΟΠΟΠΟΙΗΜΕΝΗ ΤΕΜΝΟΥΣΑ



def tropopoihmenh_Temnousa(xA,xB,xC,maxEpanalipseis=1000,eps=1e-6):
    x0=xA
    x1=xB
    x2=xC

    for i in range (maxEpanalipseis):

        q = g(x0)/g(x1)
        r = g(x2)/g(x1)
        s = g(x2)/g(x0)

        if abs((q-1)*(r-1)*(s-1)) < eps : #απαγορεθεται η διαρειση με το 0(να μην ειναι το ιδιο σημειο)
            return None, i+1
        
        xn = x2 - ((r*(r-q)*(x2-x1) + (1-r)*s*(x2-x0)) / ((q-1)*(r-1)*(s-1)))
                   
        if abs(xn-x2) < eps: #αν η αλλαγη ειναι πολυ μικρη βρηκαμε τη ριζα
            return xn,i+1

        x0=x1 #αλλαζουμε τα σημεια για να
        x1=x2 #συνεχισουμε στην επομενη επαναληψη
        x2=xn
        
    return x2,maxEpanalipseis



# ΚΑΝΩ ΤΟ (1) ΒΡΙΣΚΩ ΤΙΣ ΡΙΖΕΣ ΣΤΟ ΔΙΑΣΤΗΜΑ [-2,2]



diastima=[(-1.5,-1.2),(-0.8,-0.4),(0.1,0.3),(0.45,0.6),(1.0,1.3)]

for a,b in diastima:
    mid=(a+b)/2 # χρειαζομσι ενα 3ο σημείο για να καλέσω τη συνάρτηση
    
    rizaNewton,epanalipseisNewton = tropopoihmenh_NewtonRaphson(a)
    rizaDixo, epanalipseisDixo = tropopoihmenh_Dixotomhsh(a,b)
    rizaTemnousa, epanalipseisTemnousa = tropopoihmenh_Temnousa(a,mid,b)

    print(f"    ΤΡΟΠΟΠΟΙΗΜΕΝΗ NEWTON-RAPHSON, Προσέγγιση Ρίζας: {rizaNewton:.7}, Επαναληψεις: {epanalipseisNewton}")
    print(f"    ΤΡΟΠΟΠΟΙΗΜΕΝΗ ΔΙΧΟΤΟΜΗΣΗ, Προσέγγιση Ρίζας: {rizaDixo:.7f}, Επαναληψεις: {epanalipseisDixo}")
    print(f"    ΤΡΟΠΟΠΟΙΗΜΕΝΗ ΤΕΜΝΟΥΣΑ, Προσέγγιση Ρίζας: {rizaTemnousa:.7f}, Επαναληψεις: {epanalipseisTemnousa}")
    print()



# ΚΑΝΩ ΤΟ (2) ΕΚΤΕΛΩ ΤΟΝ ΑΛΓΟΡΙΘΜΟ 20 ΦΟΡΕΣ ΝΑ ΔΩ ΑΝ ΣΥΓΚΛΙΝΕΙ ΣΤΟΝ ΙΔΙΟ ΑΡΙΘΜΟ



print()
print("                                ΔΕΥΤΕΡΟ ΕΡΩΤΗΜΑ:")
print()
print()

a=0.1 #επιλέγω ενα διάστημα απο προηγουμένως
b=0.3 

print("ΕΛΕΓΧΩ ΑΝ Η ΤΡΟΠΟΠΟΙΗΜΕΝΗ ΔΙΧΟΤΟΜΗΣΗ ΣΥΓΚΛΙΝΕΙ, ΔΗΛΑΔΗ ΕΑΝ ΟΙ ΕΠΑΝΑΛΗΨΕΙΣ ΕΙΝΑΙ ΟΙ ΙΔΙΕΣ.")
print()

for i in range(20):
    rizaDixo, epanalipseisDixo = tropopoihmenh_Dixotomhsh(a,b)
    print(f"    Προσέγγιση Ρίζας: {rizaDixo:.7f}, Επαναληψεις: {epanalipseisDixo}")


print()
print("ΣΥΓΚΛΙΝΕΙ ΠΑΝΤΑ ΜΕ ΤΟΝ ΙΔΙΟ ΑΡΙΘΜΟ ΕΠΑΝΑΛΗΨΕΩΝ ΣΤΟ ΙΔΙΟ ΔΙΑΣΤΗΜΑ.")



# ΚΑΝΩ ΤΟ (3) 100 ΕΚΤΕΛΕΣΕΙΣ κλασσικες vs τροποποιημενες


print()
print()
print("                                ΤΡΙΤΟ ΕΡΩΤΗΜΑ:")
print()
print()

#να οι κλασσικες απο τη προηγουμενη ασκηση
def dixotomhsh(a,b,maxEpanalipseis=1000,eps=1e-6):
    
    for i in range (maxEpanalipseis):
        mid = (a+b)/2

        if (abs(b-a) < 2*eps) or (abs(g(mid))<eps): # το διαστημα να ειναι σημειο ή το μεσο να ειναι ριζα
            return mid, i+1
        
        if (g(a) * g(mid) < 0): # Bolzano
            b = mid
            
        else:
            a = mid

    return (a+b)/2, maxEpanalipseis


def newtonRaphson(x,maxEpanalipseis=1000,eps=1e-6):
    xn=x
    for i in range (maxEpanalipseis):
        
        if dg(xn) == 0: #απαγορευεται η διαιρεση με το 0
            return None,i+1
        
        xn1 = xn - g(xn)/dg(xn) #εδω η εφαπτομενη τεμνει τον αξονα χ
        if abs(xn1 - xn) < eps: #αν η αλλαγη ειναι πολυ μικρη βρηκαμε τη ριζα
            return xn1,i+1
        
        xn=xn1 #προχωραμε στην επομενη επαναληψη με τη νεα προσεγγιση ριζας
        
    return xn,maxEpanalipseis


def temnousa(xA,xB,maxEpanalipseis=1000,eps=1e-6):
    x0=xA
    x1=xB

    for i in range (maxEpanalipseis):

        if abs(g(x1)-g(x0)) < eps: #απαγορευεται η διαρειση με το 0(να μην ειναι το ιδιο σημειο)
            return x1, i+1
        
        xn = x1 - (g(x1)*(x1-x0)) / (g(x1)-g(x0))
        if abs(xn-x1) < eps: #αν η αλλαγη ειναι πολυ μικρη βρηκαμε τη ριζα
            return xn,i+1

        x0=x1 #αλλαζουμε τα σημεια για να
        x1=xn #συνεχισουμε στην επομενη επαναληψη
        
    return x1,maxEpanalipseis



sumRepsN=0
sumRepsTN=0

sumRepsD=0
sumRepsTD=0

sumRepsT=0
sumRepsTT=0

for i in range(100):

        a=random.uniform(-0.8,1.7)
        b=random.uniform(-1.2,1.1)
        #το α πρεπει να ειναι < β ετσι ωστε να μην υπαρχει σφαλμα
        if a>b: 
            temp=a
            a=b
            b=temp
        mid=(a+b)/2.0
        
        rizaN, repsN = newtonRaphson(a)
        rizaTN, repsTN = tropopoihmenh_NewtonRaphson(a)
        sumRepsN += repsN
        sumRepsTN += repsTN

        rizaD, repsD = dixotomhsh(a,b)
        rizaTD, repsTD = tropopoihmenh_Dixotomhsh(a,b)
        sumRepsD += repsD
        sumRepsTD += repsTD
        
        rizaT, repsT = temnousa(a,b)
        rizaTT, repsTT = tropopoihmenh_Temnousa(a,mid,b)
        sumRepsT += repsT
        sumRepsTT += repsTT

print()
print("ΜΕΣΟΣ ΟΡΟΣ ΕΠΑΝΑΛΗΨΕΩΝ ΓΙΑ 100 ΔΙΑΦΟΡΕΤΙΚΕΣ ΑΡΧΙΚΟΠΟΙΗΣΕΙΣ:")
print()

      
print(f"         NEWTON-RAPHSON: {sumRepsN/100:.3f}")
print(f"         ΤΡΟΠΟΠΟΙΗΜΕΝΗ NEWTON-RAPHSON: {sumRepsTN/100:.3f}")
print("                              -")
      
print(f"         ΔΙΧΟΤΟΜΗΣΗ: {sumRepsD/100:.3f}")
print(f"         ΤΡΟΠΟΠΟΙΗΜΕΝΗ ΔΙΧΟΤΟΜΗΣΗ: {sumRepsTD/100:.3f}")
print("                              -")

print(f"         ΤΕΜΝΟΥΣΑ: {sumRepsT/100:.3f}")
print(f"         ΤΡΟΠΟΠΟΙΗΜΕΝΗ ΤΕΜΝΟΥΣΑ: {sumRepsTT/100:.3f}")
print("                              -")



        


















# 1Η ΑΣΚΗΣΗ

import math
import numpy as np
import matplotlib.pyplot as plt

def f(x):
    result = 14*x*np.exp(x-2) - 12*np.exp(x-2) - 7*x**3 + 20*x**2 - 26*x + 12 # η συναρτηση που δινετε
    return result

def df(x):
    result = 14*np.exp(x-2) + 14*x*np.exp(x-2) - 12*np.exp(x-2) - 21*x**2 + 40*x - 26 # η παραγωγοσ τησ συναρτησης
    return result


x = np.linspace(0,3,450) # δημιουργεια γραφικης παραστασης στα ορια 0,3 φτιαχνωντας 450 σημεια 
y = f(x)

plt.plot(x,y,label="f(x)") # υπολογιζει τις τιμες
plt.title("ΓΡΑΦΙΚΗ ΠΑΡΑΣΤΑΣΗ")

plt.xlabel("ΑΞΟΝΑΣ Χ")
plt.ylabel("ΑΞΟΝΑΣ f(x)")

plt.grid()
plt.xlim(-1,5)
plt.savefig("graph.png", dpi=300)  # αποθηκεύει
plt.show()



print("                                  1Η ΑΣΚΗΣΗ")
print()


# ΚΑΝΩ ΤΟ (α) ΕΡΩΤΗΜΑΜ - ΜΕΘΟΔΟΣ ΔΙΧΟΤΟΜΗΣΗΣ    



def dixotomhsh(a,b,maxEpanalipseis=1000,eps=1e-6):
    
    for i in range (maxEpanalipseis):
        mid = (a+b)/2

        if (abs(b-a) < 2*eps) or (abs(f(mid))<eps): # το διαστημα να ειναι σημειο ή το μεσο να ειναι ριζα
            return mid, i+1
        
        if (f(a) * f(mid) < 0): # Bolzano
            b = mid
            
        else:
            a = mid

    return (a+b)/2, maxEpanalipseis


a=np.arange(0,0.9,0.09) #βαζω τυχαιες τιμες στο πεδιο
b=np.arange(1,1.9,0.09) #10 διαφορετικες αρχικοποιησεις

print("                 ΜΕΘΟΔΟΣ ΔΙΧΟΤΟΜΗΣΗΣ : ΓΙΑ ΤΗ 1η ΡΙΖΑ")
print()
print()

sumDixotomisi1=0
plDixotomisi1=0

for i,j in zip(a,b):
    riza,epanalipseis = dixotomhsh(i,j)
    sumDixotomisi1 += epanalipseis
    plDixotomisi1 += 1
    
    print(f"ΓΙΑ ΤΙΣ ΤΙΜΕΣ a,b = {i:.3f},{j:.3f}:")
    print(f"    Προσεγγιση Ριζας: {riza:.6f}, Επαναληψεις: {epanalipseis}")
    print()

print("ΜΕΣΟΣ ΟΡΟΣ ΕΠΑΝΑΛΗΨΕΩΝ ΓΙΑ ΤΗ 1η ΡΙΖΑ:", sumDixotomisi1 / plDixotomisi1)
print()


c=np.arange(1,1.75,0.075) #βαζω τυχαιες τιμες στο πεδιο
d=np.arange(2,2.75,0.075) #10 διαφορετικες αρχικοποιησεις

print()
print("                 ΜΕΘΟΔΟΣ ΔΙΧΟΤΟΜΗΣΗΣ : ΓΙΑ ΤΗ 2η ΡΙΖΑ")
print()
print()

sumDixotomisi2=0
plDixotomisi2=0

for i,j in zip(c,d):
    riza,epanalipseis = dixotomhsh(i,j)
    sumDixotomisi2 += epanalipseis
    plDixotomisi2 += 1
    
    print(f"ΓΙΑ ΤΙΣ ΤΙΜΕΣ a,b = {i:.3f},{j:.3f}:")
    print(f"    Προσεγγιση Ριζας: {riza:.6f}, Επαναληψεις: {epanalipseis}")
    print()
 
print("ΜΕΣΟΣ ΟΡΟΣ ΕΠΑΝΑΛΗΨΕΩΝ ΓΙΑ ΤΗ 1η ΡΙΖΑ", sumDixotomisi2 / plDixotomisi2)
print()



# ΚΑΝΩ ΤΟ (β) ΕΡΩΤΗΜΑ - ΜΕΘΟΔΟΣ NEWTON - RAPHSON




def newtonRaphson(x,maxEpanalipseis=1000,eps=1e-6):
    xn=x
    for i in range (maxEpanalipseis):
        
        if df(xn) == 0: #απαγορευεται η διαιρεση με το 0
            return None,i+1
        
        xn1 = xn - f(xn)/df(xn) #εδω η εφαπτομενη τεμνει τον αξονα χ
        if abs(xn1 - xn) < eps: #αν η αλλαγη ειναι πολυ μικρη βρηκαμε τη ριζα
            return xn1,i+1
        
        xn=xn1 #προχωραμε στην επομενη επαναληψη με τη νεα προσεγγιση ριζας
        
    return xn,maxEpanalipseis


x=np.arange(0,1.25,0.125) #βαζω τυχαιες τιμες στο πεδιο - για 10 διαφορετικες αρχικοποιησεις(τετ. συγκλιση)
x2=np.arange(1.55,2.75,0.125) #βαζω τυχαιες τιμες στο πεδιο - για 10 διαφορετικες αρχικοποιησεις

print()
print("                 ΜΕΘΟΔΟΣ NEWTON-RAPHSON : ΓΙΑ ΤΗ 1η ΡΙΖΑ")
print()
print()

sumNewton1 = 0
plNewton1 = 0

for i in x:
    riza,epanalipseis = newtonRaphson(i)
    sumNewton1 += epanalipseis
    plNewton1 += 1
    
    if riza is None:
        print(f"ΓΙΑ ΤΗ ΤΙΜΗ x = {i:.3f}:")
        print("    Απετυχε")
        print()
        sumNewton1 -= epanalipseis
        plNewton1 -= 1
        
    
    else:
        print(f"ΓΙΑ ΤΗ ΤΙΜΗ x = {i:.3f}:")
        if (epanalipseis<10):
            eidos=True;
        else:
            eidos=False
        print(f"    Προσεγγιση Ριζας: {riza:.6f}, Επαναληψεις: {epanalipseis}, Τετραγωνικη Συγκλιση: {eidos}")
        print()

print("ΜΕΣΟΣ ΟΡΟΣ ΕΠΑΝΑΛΗΨΕΩΝ ΓΙΑ ΤΗ 1η ΡΙΖΑ", sumNewton1 / plNewton1)
print()

print()
print("                 ΜΕΘΟΔΟΣ NEWTON-RAPHSON : ΓΙΑ ΤΗ 2η ΡΙΖΑ")
print()
print()

sumNewton2 = 0
plNewton2 = 0

for i in x2:
    riza,epanalipseis = newtonRaphson(i)
    sumNewton2 += epanalipseis
    plNewton2 += 1
    
    if riza is None:
        print(f"ΓΙΑ ΤΗ ΤΙΜΗ x = {i:.1f}:")
        print("    Απετυχε")
        print()
        sumNewton2 -= epanalipseis
        plNewton2 -= 1
    
    else:
        print(f"ΓΙΑ ΤΗ ΤΙΜΗ x = {i:.1f}:")
        if (epanalipseis<13):
            eidos=True;
        else:
            eidos=False
        print(f"    Προσεγγιση Ριζας: {riza:.6f}, Επαναληψεις: {epanalipseis}, Τετραγωνικη Συγκλιση: {eidos}")
        print()

print("ΜΕΣΟΣ ΟΡΟΣ ΕΠΑΝΑΛΗΨΕΩΝ ΓΙΑ ΤΗ 2η ΡΙΖΑ", sumNewton2 / plNewton2)
print()
            


# ΚΑΝΩ ΤΟ (γ) ΕΡΩΗΤΜΑ - ΜΕΘΟΔΟΣ ΤΕΜΝΟΥΣΑΣ




def temnousa(xA,xB,maxEpanalipseis=1000,eps=1e-7):
    x0=xA
    x1=xB

    for i in range (maxEpanalipseis):

        if abs(f(x1)-f(x0)) < 1e-15: #απαγορεθεται η διαρειση με το 0(να μην ειναι το ιδιο σημειο)
            return x1, i+1
        
        xn = x1 - (f(x1)*(x1-x0)) / (f(x1)-f(x0))
        if abs(xn-x1) < eps: #αν η αλλαγη ειναι πολυ μικρη βρηκαμε τη ριζα
            return xn,i+1

        x0=x1 #αλλαζουμε τα σημεια για να
        x1=xn #συνεχισουμε στην επομενη επαναληψη
        
    return x1,maxEpanalipseis


a=np.arange(0,0.9,0.09) #βαζω τυχαιες τιμες στο πεδιο
b=np.arange(0.1,1,0.09) #10 διαφορετικες αρχικοποιησεις

print()
print("                 ΜΕΘΟΔΟΣ ΤΕΜΝΟΥΣΑΣ : ΓΙΑ ΤΗ 1η ΡΙΖΑ")
print()
print()

sumTemnousa1 = 0
plTemnousa1 = 0

for i,j in zip(a,b):
    riza,epanalipseis = temnousa(i,j)
    sumTemnousa1 += epanalipseis
    plTemnousa1 += 1
    
    if riza is None:
        print(f"ΓΙΑ ΤΙΣ ΤΙΜΕΣ a,b = {i:.3f},{j:.3f}:")
        print("    Απετυχε")
        print()
        sumTemnousa1 -= epanalipseis
        plTemnousa1 -= 1
        
    
    else:
        print(f"ΓΙΑ ΤΙΣ ΤΙΜΕΣ a,b = {i:.3f},{j:.3f}:")
        print(f"    Προσεγγιση Ριζας: {riza:.6f}, Επαναληψεις: {epanalipseis}")
        print()

print("ΜΕΣΟΣ ΟΡΟΣ ΕΠΑΝΑΛΗΨΕΩΝ ΓΙΑ ΤΗ 1η ΡΙΖΑ", sumTemnousa1 / plTemnousa1)
print()

c=np.arange(1.5,1.7,0.02) #βαζω τυχαιες τιμες στο πεδιο
d=np.arange(2.1,3,0.09) #10 διαφορετικες αρχικοποιησεις

print()
print("                 ΜΕΘΟΔΟΣ ΤΕΜΝΟΥΣΑΣ : ΓΙΑ ΤΗ 2η ΡΙΖΑ")
print()
print()

sumTemnousa2 = 0
plTemnousa2 = 0

for i,j in zip(c,d):
    riza,epanalipseis = temnousa(i,j)
    sumTemnousa2 += epanalipseis
    plTemnousa2 += 1
    
    if riza is None:
        print(f"ΓΙΑ ΤΙΣ ΤΙΜΕΣ a,b = {i:.3f},{j:.3f}:")
        print("    Απετυχε")
        print()
        sumTemnousa2 -= epanalipseis 
        plTemnousa2 -= 1
    
    else:
        print(f"ΓΙΑ ΤΙΣ ΤΙΜΕΣ a,b = {i:.3f},{j:.3f}:")
        print(f"    Προσεγγιση Ριζας: {riza:.6f}, Επαναληψεις: {epanalipseis}")
        print()

print("ΜΕΣΟΣ ΟΡΟΣ ΕΠΑΝΑΛΗΨΕΩΝ ΓΙΑ ΤΗ 2η ΡΙΖΑ", sumTemnousa2 / plTemnousa2)
print()









     
        
    


    
    

    
    
    
    
        

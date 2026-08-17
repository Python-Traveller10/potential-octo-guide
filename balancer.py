import numpy as np
import colorama as cr
import os
import time
from copy import deepcopy

def breakdown(unit : str):
    if unit.isalpha():
        return unit, 1
    else:
        if unit[1].isalpha():
            return unit[: 2], int(unit[2 :])
        else:
            return unit[0], int(unit[1: ])
        
def parse(inp : list[str]) -> list[dict]:
    out = []

    for rnt in inp:
        units = []
        b_units = []
        udict = {}
        while rnt != '':
            if rnt[0] == '(':
                for i in range(rnt.find(')') + 1, len(rnt)):
                    if rnt[i] == '(' or rnt[i].isupper():
                        b_units.append(rnt[: i])
                        rnt = rnt[i :]
                        break
                    if i == len(rnt) - 1:
                        b_units.append(rnt)
                        rnt = ''
                        break
            else:
                if len(rnt) == 1:
                    units.append(rnt)
                    rnt = ''
                else:
                    for i in range(1, len(rnt)):
                        if rnt[i] == '(' or rnt[i].isupper():
                            units.append(rnt[: i])
                            rnt = rnt[i :]
                            break
                        if i == len(rnt) - 1:
                            units.append(rnt)
                            rnt = ''
                            break
        for unit in b_units:
            coeff = int(unit[unit.find(')') + 1 :])
            unit = unit[1 : unit.find(')')]
            while unit != '':
                if len(unit) == 1:
                    units.append(unit + str(coeff))
                    unit = ''
                else:
                    for i in range(1, len(unit)):
                        if unit[i].isupper():
                            units.append(breakdown(unit[: i])[0] + str(breakdown(unit[: i])[1] * coeff))
                            unit = unit[i :]
                            break
                        if i == len(unit) - 1:
                            units.append(breakdown(unit)[0] + str(breakdown(unit)[1] * coeff))
                            unit = ''
                            break
        for unit in units:
            element, value = breakdown(unit)
            if element in udict.keys():
                udict[element] = udict[element] + value
            else:
                udict.update({element : value})
        out.append(udict)

    elekeys = []
    for i in out:
        elekeys = elekeys + list(i.keys())

    elekeys = list(set(elekeys))
    for i in range(len(out)):
        for key in elekeys:
            if key not in out[i].keys():
                out[i].update({key : 0})

    return out

def psolve(A2, B2, X, rng):
    tosub = []
    for i in range(len(B2)):
        tosub.append(A2[i].pop(0))
    for i in range(1, rng + 1):
        if i == 1:
            X.append(1)
        else:
            X[len(X) - 1] = i        
        for j in range(len(B2)):
            B2[j] = B2[j] + (tosub[j] * -1)
        if len(A2[0]) == len(A2):
            X2 = X
            X = X + list(np.linalg.solve(np.array(A2), np.array(B2)))
            for j in X:
                if int(j) != j:
                    X = X2
                    break
            else:
                return X
        else:
            sol = psolve(deepcopy(A2), deepcopy(B2), deepcopy(X), rng)
            if sol != 0:
                return sol
    return 0

def asolve(A2, X, rng):
    for i in range(1, rng + 1):
        if i == 1:
            X.append(1)
        else:
            X[len(X) - 1] = i
        if len(A2[0]) == len(X):
            mysum = 0
            for j in A2:
                mysum = 0
                for k in range(len(j)):
                    mysum = mysum + (j[k] * X[k])
                if mysum != 0:
                    break
            else:
                return X
        else:
            sol = asolve(deepcopy(A2), deepcopy(X), rng)
            if sol != 0:
                return sol
    return 0

def hcf(arr : list) -> int:
    for i in range(len(arr)):
        arr[i] = int(arr[i])
    minval = min(arr)
    fac = []
    for i in range(1, minval + 1):
        if minval % i == 0:
            fac.append(i)
    for factor in fac[:: -1]:
        for num in arr:
            if num % factor != 0:
                break
        else:
            return factor

cr.init(autoreset = True)
os.system('cls')
print(cr.Fore.RED + cr.Style.BRIGHT + 'BALANCE CHEMICAL EQUATIONS\n' + cr.Fore.YELLOW + cr.Style.BRIGHT + '- By Soham Joshi\n')
print(cr.Fore.WHITE + cr.Style.BRIGHT + 'Enter the Unbalanced Equation: ', end = '')
A, B, X = [], [], []

try:
    output_reactants, output_products = input('').split(' = ')
    output_reactants, output_products = output_reactants.split(' + '), output_products.split(' + ')
    reactants = parse(output_reactants)
    products = parse(output_products)
    elements = list(reactants[0].keys())

    for e in elements:
        elcoff = []
        for r in reactants:
            elcoff.append(r[e])
        for p in products:
            elcoff.append(p[e] * -1)
        A.append(elcoff)
        B.append(0)
except:
    os.system('cls')
    print(cr.Fore.WHITE + cr.Style.BRIGHT + 'Invalid Input, Please Try Again')
    time.sleep(3)
    exit()

try:
    if len(A) == len(A[0]):
        X = np.linalg.solve(np.array(A), np.array(B))
    elif len(A) > len(A[0]):
        rng = 1
        while True:
            X = asolve(deepcopy(A), deepcopy(B), [], rng)
            if X == 0:
                rng = rng + 1
            else:
                break
    else:
        rng = 1
        while True:
            X = psolve(deepcopy(A), deepcopy(B), [], rng)
            if X == 0:
                rng = rng + 1
            else:
                break
except np.linalg.LinAlgError:
    rng = 1
    while True:
        X = asolve(deepcopy(A), [], rng)
        if X == 0:
            rng = rng + 1
        else:
            break
except:
    os.system('cls')
    print(cr.Fore.WHITE + cr.Style.BRIGHT + 'Invalid Input, Please Try Again')
    time.sleep(3)
    exit()

if 0 in X:
    for i in range(len(X)):
        X[i] = 1

myhcf = hcf(deepcopy(list(X)))
if myhcf != 1:
    for i in range(len(X)):
        X[i] = X[i] / myhcf

print()
print(cr.Fore.WHITE + cr.Style.BRIGHT + 'Balanced Equation is:', end = '\n\n')
output = output_reactants + output_products

for i in range(len(X)):
    print(cr.Fore.WHITE + cr.Style.BRIGHT + str(int(X[i])), end = ' ')
    print(output[i], end = '')
    if i == len(output_reactants) - 1:
        print(' = ', end = '')
    elif i == len(output) - 1:
        pass
    else:
        print(' + ', end = '')

print('\n')
input('Press Enter to Exit... ')
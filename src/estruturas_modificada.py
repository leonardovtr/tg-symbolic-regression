import math


def densidade(x, alcali): # densidade volumétrica (g/cm3)
    coeficientes = {
        "Li": [6.18793772e-07, -3.04058495e-04, 2.23906107e-02, 1.80030307e+00],
        "Na": [8.33611568e-07, -2.88919294e-04, 2.43912427e-02, 1.83140165e+00],
        "K":  [1.77578300e-07, -1.83696646e-04, 1.82281942e-02, 1.87344349e+00],
        "Rb": [-2.64797571e-07, -2.13375668e-04, 3.89112075e-02, 1.85874212e+00],
        "Cs": [1.37359402e-06, -4.97760069e-04, 5.96118669e-02, 1.84822710e+00]
    }

    if alcali not in coeficientes:
        raise ValueError(f"Álcali '{alcali}' não reconhecido. Use um dos seguintes: {list(coeficientes.keys())}")

    a, b, c, d = coeficientes[alcali]
    
    return a*x**3 + b*x**2 + c*x + d
    
def n4(x, alcali):
    coeficientes = {
        "Li": [ 7.82512559e-10  ,2.27945471e-08 ,-1.77575849e-05  ,8.35415575e-04, 2.22664898e-03,  2.77330913e-02],
        "Na": [ 5.82587347e-11 , 1.62096311e-07 ,-2.50707319e-05 , 8.83693691e-04, 4.16157503e-03, 2.61344405e-02],
        "K":  [-4.14295035e-09,  1.10286430e-06 ,-9.90364256e-05  ,3.33358962e-03, -2.89849116e-02,  1.42540137e-01],
        "Rb": [-5.50308446e-09 , 1.27087664e-06 ,-1.03472313e-04  ,3.26191807e-03, -2.65563534e-02,  1.37474249e-01],
        "Cs": [ 3.79957724e-08 ,-4.52541521e-06  ,1.77101650e-04, -2.68030984e-03, 2.52927665e-02, -3.21742647e-03]
    }

    if alcali not in coeficientes:
        raise ValueError(f"Álcali '{alcali}' não reconhecido. Use um dos seguintes: {list(coeficientes.keys())}")

    a, b, c, d, e, f = coeficientes[alcali]

    return a*x**5 + b*x**4 + c*x**3 + d*x**2 + e*x + f


def calcular_colunas(x, alcali, F_experimental = None, C_experimental = None):

    MOLAR_MASS_NA = 22.989
    MOLAR_MASS_LI = 6.941
    MOLAR_MASS_B = 10.811
    MOLAR_MASS_O = 15.999
    MOLAR_MASS_K = 39.0983
    MOLAR_MASS_CS = 132.905
    MOLAR_MASS_CA = 40.078
    MOLAR_MASS_RB = 85.4678
    MOLAR_MASS_BA = 137.327
    MOLAR_MASS_SR = 87.62
    MOLAR_MASS_ZN = 65.38
    MOLAR_MASS_MG = 24.305

    if alcali == "Na":
        R_ALCALI = 2.37

        MOLAR_MASS_ALCALI = MOLAR_MASS_NA
        energy = 962
    elif alcali == "Li":
        R_ALCALI = 1.94
        MOLAR_MASS_ALCALI = MOLAR_MASS_LI
        energy = 1372
    elif alcali == "K":
        R_ALCALI = 2.90
        MOLAR_MASS_ALCALI = MOLAR_MASS_K
        energy = 493 # 493
    elif alcali == "Cs":
        R_ALCALI = 3.04 #(3.34 é o valor original) (3,75 foi o melhor ajuste)
        MOLAR_MASS_ALCALI = MOLAR_MASS_CS
        energy =  431 # valor original de 105.63
    elif alcali == "Ca":
        R_ALCALI = 2.35
        MOLAR_MASS_ALCALI = MOLAR_MASS_CA
        energy = 1389
    elif alcali == "Rb":  # Caso do Rubídio
        R_ALCALI = 2.95  # Valor aproximado do raio iônico do Rb (valor original de 3.03) (O atual em 09/10 é 2.95)
        MOLAR_MASS_ALCALI = MOLAR_MASS_RB
        energy = 452  # 457.72 oeriginal Energia de dissociação para o Rb, ajustada conforme o sistema (O atual é 400)
    elif alcali == "Ba":  # Caso do Rubídio
        R_ALCALI = 2.77  
        MOLAR_MASS_ALCALI = MOLAR_MASS_BA
        energy = 980  # Energia de dissociação para o Rb, ajustada conforme o sistema
    elif alcali == "Sr":  # Caso do Rubídio
        R_ALCALI = 2.56  
        MOLAR_MASS_ALCALI = MOLAR_MASS_SR
        energy = 1263  # Energia de dissociação para o Rb, ajustada conforme o sistema
    elif alcali == "Zn":  # Caso do Rubídio
        R_ALCALI = 2.03  
        MOLAR_MASS_ALCALI = MOLAR_MASS_ZN
        energy = 1471  # Energia de dissociação para o Rb, ajustada conforme o sistema
    elif alcali == "Mg":  # Caso do Rubídio
        R_ALCALI = 2.01  
        MOLAR_MASS_ALCALI = MOLAR_MASS_MG
        energy = 1402  # Energia de dissociação para o Rb, ajustada conforme o sistema


    else:
        raise ValueError("Álcali inválido. Escolha entre 'Na', 'Li' ou 'K'.")

################### ABAIXO ESTÁ O CÁLCULO DAS COLUNAS PROPOSTAR POR SHI, PORÉM EXPANDIDO PARA OS DEMAIS ÁLCALIS########################    
    # Coluna B: = A / 100 - A.
    B = x / (100 - x)

    # Coluna C: Polinômio de ajuste (Densidade)
    #C = 1.8314+0.02439*(x)-2.8892*(10**(-4))*(x**2)+8.33618*(10**(-7))*(x**3)
    if C_experimental is not None:
        C = C_experimental
    else:
        C = densidade(x,alcali)
    
    # Coluna D: =3*B+5
    D = 3 * B + 5

    # Coluna E
    E = C * 0.6022 * D / ((B * (2 * MOLAR_MASS_ALCALI +
                          MOLAR_MASS_O)) + 2 * MOLAR_MASS_B + 3 * MOLAR_MASS_O)


    #F = 0.03067+0.00166*(x)+0.00103*(x**2)-2.88628*(10**(-5))*(x**3)+1.97689*(10**(-7))*(x**4)
    if F_experimental is not None:
        F = F_experimental
    else:
        F = n4(x, alcali)
    # Coluna G (N3)
    G = 1 - F

    # Coluna H 
    H = B * 2 / D

    # Coluna I (B4)
    I = G * 2 / D

    # Coluna J (B3)
    J = F * 2 / D 

    # Coluna K
    K = (B + 3) / D

    # Coluna L
    L = ((4/3) * math.pi) * ((3 * I * 1.178**3) +
                             (4 * J * 1.207**3)) / (3 * I + 4 * J)

    # Coluna M
    M = L * E * K

    # Coluna N
    N = (0.395 / (1 - 0.395)) * E * (4/3) * math.pi * I * (1.178**3) + \
        (0.26 / (1 - 0.26)) * E * (4/3) * math.pi * J * (1.207**3)

    # Coluna O
    O = (L * (3/4) / math.pi) ** (1/3)

    # Coluna P: Ajustada para o respectivo raio iônico do álcali
    P = R_ALCALI - O

    # Coluna Q
    Q = (4/3) * math.pi * (P**3) * E * H

    # Coluna R
    R = Q + N + M

    # Coluna S
    S = D * C * 6.022e23 / \
        ((B * (2 * MOLAR_MASS_ALCALI + MOLAR_MASS_O)) +
         (2 * MOLAR_MASS_B + 3 * MOLAR_MASS_O))

    # Coluna T
    T = S * 2 * B / (B * 3 + 5)

    # Coluna U
    U = S * 2 / (B * 3 + 5)

    # Coluna V
    V = S * 0.0209 / (2 * D)

    # Coluna W
    W = (U * F) / 2

    # Coluna X
    X = N + M

    # Coluna Y
    Y = (R - X) / X

    # Coluna Z
    Z = Y ** (1/3)

    # Coluna AA
    AA = 1 / E

    # Coluna AB
    AB = H * energy + I * 655 + J * 3382

    # Coluna AC
    AC = 2 * R * AB / AA

    # Coluna AD
    AD = 0.27828 + 9.252e-5 * x

    # Coluna AE
    AE = AC / (2 * (1 + AD))
    
########### A PARTIR DAQUI FORAM FEITOS DEFINIÇÕES ALÉM DOS PROPOSTOS POR SHI ###############
    
    M_ALCALI_OXIDE = 2 * MOLAR_MASS_ALCALI + MOLAR_MASS_O
    M_FORMER_OXIDE = 2 * MOLAR_MASS_B + 3 * MOLAR_MASS_O

# Calcular massa molar média do vidro
    M = (x/100) * M_ALCALI_OXIDE + ((100 - x)/100) * M_FORMER_OXIDE

# Calcular volume molar em cm3/mol ao invés de A3/atoms
    
    VM = M / C  # massa molar/densidade volumétrica -> cm3/mol
    AF = 2 * R * AB / VM   ### Aqui é o modelo de Shi levando em consideração o volume molar em cm3/mol ao invés de A3/atoms (mais preciso)
    ### O termo AF leva em consideração AB de maneira errada pois a ponderação é feita pela fração atômica ao invés da fração molar.
    ### Porém o termo AB é correto para a Tg, mas falha para E (módulo de Young). A correção foi feita na coluna AI

######### ESSE BLOCO É RESPONSÁVEL POR CALCULAR AS FRAÇÕES DE BORO EM COORDENAÇÃO 3 E 4##############
    ############################ESSA BLOCO FOI DESCONSIDERADO POIS ERA IMPRECISO#####################
    XBO3 = ((100-x)/100)*(1-F)
    XBO4 = ((100-x)/100)*F
    XM2O = x / 100

    AG = XBO3 * 655 + XBO4*3382 + XM2O*energy #kJ/mol

    AH = 2 * R * (AG/VM)
    AJ = (2*R *((1-(F/1.8))*655 + (F/1.8)*3382 +  XM2O*energy)) / VM
########################################################################################    
######### ESSE BLOCO É RESPONSÁVEL POR CALCULAR AS FRAÇÕES DE BORO EM COORDENAÇÃO 3 E 4 CORRETAMENTE ######
 
    x_m2o =  x

    x_b2o3 = 100.0 - x_m2o
    total_boron = 2 * x_b2o3
    moles_bo4 = total_boron * F
    moles_bo3 = total_boron * (1 - F)
    total_moles = x_m2o + moles_bo3 + moles_bo4
    # Frações molares normalizadas
    X_M2O = x_m2o / total_moles
    X_BO3 = moles_bo3 / total_moles
    X_BO4 = moles_bo4 / total_moles
    ################################
    ########ENERGIA PONDERADA#######
    AK = X_BO3 * 655 + X_BO4*3382 + X_M2O*energy
    ############################################
    ##################MODELO DE SHI CORRIGIDO#############
    
    AI = 2 * R * (AK / VM)

    resultado = {
        "B": B, "C": C, "D": D, "E": E, "F": F, "G": G, "H": H, "I": I, "J": J, "K": K,
        "L": L, "M": M, "N": N, "O": O, "P": P, "Q": Q, "R": R, "S": S, "T": T, "U": U,
        "V": V, "W": W, "X": X, "Y": Y, "Z": Z, "AA": AA, "AB": AB, "AC": AC, "AD": AD, "AE": AE, "VM": VM, "AF": AF, "AG": AG, "AH": AH,
        "AJ": AJ, "AK": AK, "AI": AI
    }

    return {key: float(value) for key, value in resultado.items()}

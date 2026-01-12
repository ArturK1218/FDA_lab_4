#Лабораторная работа 4
from math import comb, sqrt, exp, pi, factorial
from scipy.integrate import quad

# Формула Бернули
def f_Bernuli(n: int, p: float, k: int) -> float:
    q = 1 - p
    return comb(n, k) * (p**k) * (q**(n - k))

# Формула Бернули для диапазона от k1 до k2 
def f_Bernuli_range(n: int, p: float,k1: int, k2: int) -> float:
    return sum(f_Bernuli(n, p, k) for k in range(k1, k2 + 1))

# Нормированная функция Гауса
def phi(x: float) -> float:
    return (1 / sqrt(2 * pi)) * exp(-x**2 / 2)

# Локальная формула Муавра-Лапласа
def local_f_Muavr_Laplas(n: int, p: float, k: int) -> float:
    q = 1 - p
    x = (k - n * p) / sqrt(n * p * q)
    return phi(x) / sqrt(n * p * q)

# Формула Пуассона
def f_Puasson(n: int, p: float, k: int) -> float:
    lam = n * p
    return ((lam ** k) / factorial(k)) * exp(-lam)

# Функция Лапласа
def f_Laplas(u: int) -> float:
    result, _ = quad(phi, 0, u)
    return result

# Интегральная формула Муавра-Лапласа
def integral_f_Muavr_Laplas(n: int,p: float, k1: int, k2: int) -> float:
    q = 1 - p

    x1 = (k1 - n * p) / sqrt(n * p * q)
    x2 = (k2 - n * p) / sqrt(n * p * q)

    return f_Laplas(x2) - f_Laplas(x1)

# Схема Бернули
def Bernuli_scheme(n: int, p: float, k: int = None, k1: int = None, k2: int = None) -> float:
    
    if (k is None) and (k1 is None and k2 is None):
        raise ValueError('Ни k, ни k1 k2 не введены! Пожалуйста, введите k или k1, k2.')
    if (k is not None) and (k1 is not None and k2 is not None):
        k1 = k2 = None

    explanation = []
    np = n * p

    if k is not None:
        explanation.append(f'Запрос: P_n(k), n={n}, p={p}, k={k}. np={np:.6f}')
        
        if n < 20:
            explanation.append(f'n < 20 -> следует использовать формулу Бернули')
            final = f_Bernuli(n, p, k)
            explanation.append(f'Результат P: {final:.6f}')
            return final, '\n'.join(explanation)

        else:
            if np >= 10:
                explanation.append(f'np >= 10 -> следует использовать локальную формулу Муавра-Лапласа')
                final = local_f_Muavr_Laplas(n, p, k)
                explanation.append(f'Результат P: {final:.6f}')
                return final, '\n'.join(explanation)

            else:
                explanation.append(f'np <= 10 следует использовать формулу Пуассона')
                final = f_Puasson(n, p, k)
                explanation.append(f'Результат P: {final:.6f}')
                return final, '\n'.join(explanation)
        
    
    else:
        if k1 > k2:
            k1, k2 = k2, k1
        explanation.append(f'Запрос: P_n(k1, k2), n={n}, p={p}, k1={k1}, k2={k2}. np={np:.6f}')

        if n < 20: 
            explanation.append(f'n < 20 -> следует применить формулу Бернули вместе с теоремой сложения вероятностей несовметных событий')
            final = f_Bernuli_range(n, p, k1, k2)
            explanation.append(f'Результат P: {final:.6f}')
            return final, '\n'.join(explanation)


        else:
            if k2 - k1 >= 20:
                explanation.append(f'k2 - k1 >= 20 -> следует применить интегральную формулу Муавра-Лапласа')
                final = integral_f_Muavr_Laplas(n, p, k1, k2)
                explanation.append(f'Результат P: {final:.6f}')
                return final, '\n'.join(explanation)

            else:
                finals =[]
                for kk in range(k1, k2+1): 
                    if np >= 10:
                        f_kk = local_f_Muavr_Laplas(n, p, kk)
                        method = 1

                    else:
                        f_kk = f_Puasson(n, p, kk)
                        method = 2
                    finals.append(f_kk)
                finals = sum(finals)

                if method == 1:
                    explanation.append('Так как np >= 10 -> следует применить локальную формулу Лапласа вместе с теоремой сложения вероятностей несовметных событий')
                    explanation.append(f'Результат P: {finals:.6f}')
                    return finals, '\n'.join(explanation)
                else:
                    explanation.append('Так как np >= 10 -> следует применить формулу Пуассона вместе с теоремой сложения вероятностей несовметных событий')
                    explanation.append(f'Результат P: {finals:.6f}')
                    return finals, '\n'.join(explanation)    

# Формула вычисления вероятности не по теореме Бернули 
def non_Bernuli_function(n_all: int, n_cpp: int, n_c_shrp: int, n_pthn: int) -> float:
    n_last = n_all - (n_cpp + n_c_shrp + n_pthn)

    p_cpp = n_cpp / n_all
    p_shrp = n_c_shrp / n_all
    p_pthn = n_pthn / n_all
    p_last = n_last / n_all

    p_n = (factorial(n_all)/(factorial(n_cpp) + factorial(n_c_shrp) + factorial(n_pthn))) + pow(p_cpp, n_cpp) + pow(p_shrp, n_c_shrp) + pow(p_pthn, n_pthn) + pow(p_last, n_last)
    return f'Вероятность равна {p_n}'
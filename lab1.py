import math
import time
import matplotlib.pyplot as plt

K = 500

def naive_pow(a, y, b):
    r = 1 % b
    for i in range(y):
        r = r * a % b
    return r

def count_naive(a, b, c):
    count = 0
    for y in range(b):
        if naive_pow(a, y, b) == c:
            count += 1
    return count

def count_fastpow(a, b, c):
    count = 0
    for y in range(b):
        if pow(a, y, b) == c:
            count += 1
    return count

def count_iter(a, b, c):
    count = 0
    r = 1 % b
    for y in range(b):
        if r == c:
            count += 1
        r = r * a % b
    return count

def sparse_Y(b):
    Y = []
    for i in range(K):
        y = i * (b - 1) // (K - 1)
        if len(Y) == 0 or y != Y[-1]:
            Y.append(y)
    return Y

def count_sp_naive(a, b, c):
    count = 0
    for y in sparse_Y(b):
        if naive_pow(a, y, b) == c:
            count += 1
    return count

def count_sp_fastpow(a, b, c):
    count = 0
    for y in sparse_Y(b):
        if pow(a, y, b) == c:
            count += 1
    return count

def count_sp_iter(a, b, c):
    Y = sparse_Y(b)
    count = 0
    j = 0
    r = 1 % b
    for y in range(b):
        if y == Y[j]:
            if r == c:
                count += 1
            j += 1
            if j == len(Y):
                break
        r = r * a % b
    return count

def perturbations(a, b, c):
    result = []
    for s in [1, -1]:
        result.append(((a + s) % b, b, c))
        result.append((a, b, (c + s) % b))
        if b + s >= 2:
            result.append((a % (b + s), b + s, c % (b + s)))
    return result

def sensitivity(p, p2, N=count_iter):
    n1 = N(p[0], p[1], p[2])
    n2 = N(p2[0], p2[1], p2[2])
    dp = 0
    for i in range(3):
        dp = max(dp, abs(p2[i] - p[i]) / max(abs(p[i]), 1))
    return abs(n2 - n1) / max(n1, 1) / dp

def kappa_lab(a, b, c, N=count_iter):
    best = 0
    best_p2 = None
    for p2 in perturbations(a, b, c):
        s = sensitivity((a, b, c), p2, N)
        if s > best:
            best = s
            best_p2 = p2
    return best, best_p2

def measure(func, a, b, c):
    best = None
    for i in range(3):
        start = time.time()
        func(a, b, c)
        t = time.time() - start
        if best is None or t < best:
            best = t
        if t > 1:
            break
    return best

def save_plot(name, xs, lines, xlabel, ylabel, logx, logy, bars=False):
    plt.figure(figsize=(7, 4.5))
    for label, ys in lines:
        if bars:
            plt.bar(xs, ys, label=label)
        else:
            plt.plot(xs, ys, "o-", label=label)
    if logx:
        plt.xscale("log")
    if logy:
        plt.yscale("log")
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.legend()
    plt.grid(alpha=0.4)
    plt.tight_layout()
    plt.savefig(name, dpi=150)

print("6.1. Проверочная таблица")
for a, b, c in [(2, 7, 4), (2, 7, 3), (3, 11, 1), (0, 7, 0), (0, 7, 1)]:
    print(a, b, c, count_naive(a, b, c), count_fastpow(a, b, c), count_iter(a, b, c))

print("6.2. Замеры на полном диапазоне")
bs = [100, 300, 1000, 3000, 10000]
t_naive = []
t_fast = []
t_iter = []
for b in bs:
    t_naive.append(measure(count_naive, 2, b, 1))
    t_fast.append(measure(count_fastpow, 2, b, 1))
    t_iter.append(measure(count_iter, 2, b, 1))
print("naive:", t_naive, "наклон:", round(math.log10(t_naive[4] / t_naive[2]), 2))
print("fastpow:", t_fast, "наклон:", round(math.log10(t_fast[4] / t_fast[2]), 2))
print("iter:", t_iter, "наклон:", round(math.log10(t_iter[4] / t_iter[2]), 2))
print("naive / iter при b = 10^4:", round(t_naive[4] / t_iter[4]))
print("naive при b = 10^5, оценка:", round(t_naive[4] * 100), "с")
lines = [("count_naive", t_naive), ("count_fastpow", t_fast), ("count_iter", t_iter)]
save_plot("fig_timing_full.png", bs, lines, "b", "время, с", True, True)

print("7.2.1. N(a, b, c) для c = 0, 1, ..., b-1")
for b in [7, 11, 13, 17]:
    for a in [2, 3, 5]:
        print("a =", a, "b =", b, [count_iter(a, b, c) for c in range(b)])

print("7.2.2. Возмущения a и b при b = 7")
for a in [2, 3, 5]:
    print("a =", a, "a+1:", [count_iter((a + 1) % 7, 7, c) for c in range(7)])
    print("a =", a, "a-1:", [count_iter((a - 1) % 7, 7, c) for c in range(7)])
    print("a =", a, "b+1:", [count_iter(a, 8, c) for c in range(7)])
    print("a =", a, "b-1:", [count_iter(a % 6, 6, c % 6) for c in range(7)])
max_a = 0
max_b = 0
max_c = 0
for b in [7, 11, 13, 17]:
    for a in [2, 3, 5]:
        for c in range(b):
            n = count_iter(a, b, c)
            for s in [1, -1]:
                max_a = max(max_a, abs(count_iter((a + s) % b, b, c) - n))
                max_c = max(max_c, abs(count_iter(a, b, (c + s) % b) - n))
                max_b = max(max_b, abs(count_iter(a % (b + s), b + s, c % (b + s)) - n))
print("наибольший |dN|: a:", max_a, "c:", max_c, "b:", max_b)

print("7.2.3. kappa_lab в 10 точках")
points = [(3, 17, 1), (10, 11, 10), (2, 11, 1), (3, 11, 1), (3, 7, 1),
          (5, 13, 1), (2, 7, 3), (6, 7, 1), (2, 7, 1), (2, 13, 0)]
for a, b, c in points:
    kappa, p2 = kappa_lab(a, b, c)
    print((a, b, c), "N =", count_iter(a, b, c), "kappa =", round(kappa, 2), "p' =", p2)

print("7.2.4. Переход N = 0 -> N > 0 (строгая S = бесконечность)")
for p, p2 in [((2, 7, 3), (3, 7, 3)), ((2, 13, 0), (2, 13, 1)), ((3, 11, 2), (2, 11, 2))]:
    print(p, "->", p2, "S рег. =", sensitivity(p, p2))

print("7.2.5. Все точки при b <= 50")
hist = [0] * 51
fractions = []
best_kappa = 0
best_point = None
for b in range(2, 51):
    changed = 0
    for a in range(b):
        for c in range(b):
            hist[count_iter(a, b, c)] += 1
            kappa = kappa_lab(a, b, c)[0]
            if kappa > best_kappa:
                best_kappa = kappa
                best_point = (a, b, c)
            if kappa > 0:
                changed += 1
    fractions.append(changed / (b * b))
print("точек:", sum(hist), "N = 0:", hist[0], "N >= 2:", sum(hist[2:]))
print("максимум kappa_lab:", best_kappa, "в точке", best_point)
print("kappa_lab(0, 7, 3) =", kappa_lab(0, 7, 3)[0])
save_plot("fig_hist_N.png", range(51), [("число точек", hist)], "N(a, b, c)", "число точек", False, True, True)
save_plot("fig_frac_dN.png", range(2, 51), [("доля точек с ΔN ≠ 0", fractions)], "b", "доля точек с ΔN ≠ 0", False, False)

print("8.3.1. Совпадение разреженных реализаций")
ok = True
for b in [2, 10, 100, 499, 500, 501, 1000, 10000, 100000]:
    for a in [2, 3, b - 1]:
        r1 = count_sp_naive(a % b, b, 1 % b)
        r2 = count_sp_fastpow(a % b, b, 1 % b)
        r3 = count_sp_iter(a % b, b, 1 % b)
        if r1 != r2 or r2 != r3:
            ok = False
print("все ответы совпали:", ok)

print("8.3.2. Замеры разреженной модели (больше 60 с: оценка, время растёт линейно по b)")
big = [10**3, 10**5, 10**7, 10**9, 10**12, 10**15]
t_naive = []
t_fast = []
t_iter = []
for b in big:
    t_fast.append(measure(count_sp_fastpow, 2, b, 1))
    if b <= 10**5:
        t_naive.append(measure(count_sp_naive, 2, b, 1))
    else:
        t_naive.append(t_naive[1] * b / 10**5)
    if b <= 10**9:
        t_iter.append(measure(count_sp_iter, 2, b, 1))
    else:
        t_iter.append(t_iter[3] * b / 10**9)
print("naive:", t_naive)
print("fastpow:", t_fast)
print("iter:", t_iter)
lines = [("count_sp_naive", t_naive), ("count_sp_fastpow", t_fast), ("count_sp_iter", t_iter)]
save_plot("fig_timing_sparse.png", big, lines, "b", "время, с (выше 60 с оценка)", True, True)

print("8.3.3. kappa_lab разреженной модели")
for b in [10**6, 10**9, 10**12]:
    kappa, p2 = kappa_lab(2, b, 1, count_sp_fastpow)
    print("b =", b, "kappa =", kappa, "p' =", p2)

print("8.3.4. N_sp(a, 10^12, 1)")
for a in [0, 2, 3, 5, 7, 10, 123456789, 1, 10**12 - 1]:
    print("a =", a, "N_sp =", count_sp_fastpow(a, 10**12, 1))

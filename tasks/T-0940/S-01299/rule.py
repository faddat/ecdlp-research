import math
def isp(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
def primitive_root(p):
    fs = []; m = p - 1; q = 2
    while q * q <= m:
        if m % q == 0:
            fs.append(q)
            while m % q == 0: m //= q
        q += 1
    if m > 1: fs.append(m)
    g = 2
    while any(pow(g, (p - 1) // q, p) == 1 for q in fs): g += 1
    return g
def primary_pi(p):
    """a + b*omega with a^2 - a b + b^2 = p, a = 2 mod 3, b = 0 mod 3 (primary)."""
    lim = math.isqrt(4 * p // 3) + 2
    for b in range(-lim, lim + 1):
        d = 4 * p - 3 * b * b
        if d < 0: continue
        s = math.isqrt(d)
        if s * s != d: continue
        for sg in (1, -1):
            if (b + sg * s) % 2: continue
            a = (b + sg * s) // 2
            if a * a - a * b + b * b == p and a % 3 == 2 and b % 3 == 0: return a, b
    raise ValueError(p)
UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]   # 1, w, w^2, -1, -w, -w^2 as x + y w  (w^2 = -1 - w)
def mulz(u, v):
    (x1, y1), (x2, y2) = u, v   # (x1 + y1 w)(x2 + y2 w) = x1x2 + (x1y2 + y1x2) w + y1y2 w^2, w^2 = -1 - w
    return (x1 * x2 - y1 * y2, x1 * y2 + y1 * x2 - y1 * y2)
def conj(z): x, y = z; return (x - y, -y)
def tr(z): x, y = z; return 2 * x - y
def sextic_symbol(alpha, p, pi):
    """(alpha / pi)_6 in {1,w,w^2,-1,-w,-w^2}, as a pair (x,y)."""
    a, b = pi; wp = (-a * pow(b, -1, p)) % p
    s = pow(alpha % p, (p - 1) // 6, p)
    for u in UNITS:
        if (u[0] + u[1] * wp) % p == s: return u
    raise ValueError
def rule_trace(b, p, pi=None):
    """predicted trace of y^2 = x^3 + b over F_p: -Tr( conj((4b/pi)_6) * pi )"""
    pi = pi or primary_pi(p)
    z = sextic_symbol(4 * b, p, pi)
    return -tr(mulz(conj(z), pi))

import mpmath as mp
mp.mp.dps = 30
RHS = lambda a: 2*mp.quad(lambda t: t/(mp.sqrt(a*a+t*t)*mp.expm1(t)), [0, 1, 10, mp.inf])
ast = mp.findroot(lambda a: a - RHS(a), 1.6)
print(ast, ast/(2*mp.pi))
print(mp.quad(lambda t: (mp.sqrt(ast**2+t*t)-ast)/(2*mp.sinh(t/2)**2), [0, 1, 10, mp.inf]) - ast)
iv = mp.iv; iv.dps = 30
a = iv.mpf(11)/7; s = iv.mpf(0)
for k in range(1, 12*256+1):
    t = iv.mpf(k)/256
    s += t/(iv.sqrt(a*a+t*t)*(iv.exp(t)-1))/256
print((2*s).a, a.b)   # certified lower bound vs upper end of 11/7

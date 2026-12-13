import mpmath as mp
mp.mp.dps = 30
M = P = mp.mpf(8); u0 = mp.mpf('17.2') + mp.log(mp.mpf(4) / 3)
p = lambda u: -mp.log(4 * (P + mp.exp(-u)))                 # pre-endpoint ray map
uE = mp.log((mp.exp(4 * M) - 1) / P)
vminus = mp.log((1 - mp.exp(-4 * M)) / (4 * P)); vplus = vminus + 4 * M
xs = mp.findroot(lambda x: mp.tan(x / 2) - x, 2.33); alpha = mp.sin(xs)
width = p(u0) - p(u0 - 1)
xO = -P - mp.exp(-u0)                                       # HSS Eq. (3.10), W_{-1} branch
xQm = (M / 4) * mp.lambertw(4 * xO / (mp.e**4 * M), -1); xQp = 1 / (4 * (M + xQm))
print('uE', uE, 'v-', vminus, 'v+', vplus, 'vc', p(u0))
print('margin', M - mp.log(1 + P * mp.exp(u0)) / 4)
print('x*', xs, 'alpha', alpha, '1/(2 alpha)', 1 / (2 * alpha))
print('width', width, 'cost', 1 / (2 * alpha * width))
print('vQ', mp.log(xQp), 'Page time 4M/3', 4 * M / 3)

# SPDX-License-Identifier: MIT
# sigma(X) for X < 2^62: Miller-Rabin (first 12 prime bases are
# deterministic below 3.2e23) + Pollard-Brent rho factorization.
import os
from math import gcd, prod
P = 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37
s = bytearray(b'\1') * 10000
for i in range(2, 100):
 if s[i]:
  s[i*i::i] = b'\0' * len(s[i*i::i])
M = prod(i for i in range(2, 10000) if s[i])

def prime(n):
 if n < 5:
  return n in (2, 3)
 d = n - 1
 s = (d & -d).bit_length() - 1
 d >>= s
 for a in P:
  x = pow(a, d, n)
  if 1 < x < n - 1:
   for _ in range(s - 1):
    x = x * x % n
    if x == n - 1:
     break
   else:
    return False
 return True

def rho(n):
 if n % 2 == 0:
  return 2
 c = 1
 while True:
  y = x = 2
  g = r = 1
  while g == 1:
   x = y
   for _ in range(r):
    y = (y * y + c) % n
   k = 0
   while k < r and g == 1:
    z = y
    q = 1
    for _ in range(min(256, r - k)):
     y = (y * y + c) % n
     q = q * (x - y) % n
    g = gcd(q, n)
    k += 256
   r *= 2
  if g == n:
   g = 1
   while g == 1:
    z = (z * z + c) % n
    g = gcd(abs(x - z), n)
  if g < n:
   return g
  c += 1

def fac(n):
 if n == 1:
  return []
 g = gcd(n, M)
 if 1 < g < n:
  return fac(g) + fac(n // g)
 if prime(n):
  return [n]
 d = rho(n)
 return fac(d) + fac(n // d)

def sigma(x):
 t = 1
 p = e = 0
 for q in sorted(fac(x)) + [0]:
  if q == p:
   e += 1
  else:
   if p:
    t *= (p ** (e + 1) - 1) // (p - 1)
   p, e = q, 1
 return t

f = os.listdir('/input')[0]
a = list(map(int, open('/input/' + f, 'rb').read().split()))
a = a[1:1 + a[0]]
d = {x: sigma(x) for x in a}
os.makedirs('/output', exist_ok=True)
open('/output/' + f.rsplit('.', 1)[0] + '.out', 'w').write(
 '\n'.join(str(d[x]) for x in a) + '\n')

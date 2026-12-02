// Exact circular correlations and multiplicative triangular-window sums, over
// public toy data.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using i64 = int64_t;
#ifndef FIELD
#define FIELD 4190677
#define ORDER 4194403
#define WIDTH 8186
#define CURVEB 2
#define BASEX 1
#define BASEY 1711581
#define PRIMITIVE 2
#endif
constexpr int p = FIELD, r = ORDER, T = WIDTH;
template <class X> void save(const std::string &path, const std::vector<X> &v) {
  std::ofstream s(path, std::ios::binary);
  s.write(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(X));
  if (!s)
    throw std::runtime_error(path);
}
template <class X> std::vector<X> read(const std::string &path, size_t n) {
  std::vector<X> v(n);
  std::ifstream s(path, std::ios::binary);
  s.read(reinterpret_cast<char *>(v.data()), n * sizeof(X));
  if (!s)
    throw std::runtime_error(path);
  return v;
}
template <u32 P> u32 mul(u32 a, u32 b) { return u64(a) * b % P; }
template <u32 P> u32 power(u32 a, u32 n) {
  u32 b = 1;
  while (n) {
    if (n & 1)
      b = mul<P>(b, a);
    a = mul<P>(a, a);
    n >>= 1;
  }
  return b;
}
template <u32 P, u32 gen> void transform(std::vector<u32> &a, bool inverse) {
  const int n = int(a.size());
  if ((P - 1) % n)
    throw std::logic_error("transform size");
  for (int i = 1, j = 0; i < n; ++i) {
    int b = n >> 1;
    while (j & b) {
      j ^= b;
      b >>= 1;
    }
    j ^= b;
    if (i < j)
      std::swap(a[i], a[j]);
  }
  for (int half = 1; half < n; half *= 2) {
    u32 w = power<P>(gen, (P - 1) / (2 * half));
    if (inverse)
      w = power<P>(w, P - 2);
    std::vector<u32> ws(half);
    ws[0] = 1;
    for (int i = 1; i < half; ++i)
      ws[i] = mul<P>(ws[i - 1], w);
    int cells = n / 2;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < cells; ++i) {
      int j = i & (half - 1), k = (i - j) * 2 + j;
      u32 x = a[k], y = mul<P>(ws[j], a[k + half]);
      a[k] = x + y >= P ? x + y - P : x + y;
      a[k + half] = x >= y ? x - y : x + P - y;
    }
  }
  if (inverse) {
    u32 inv = power<P>(n, P - 2);
#pragma omp parallel for
    for (int i = 0; i < n; ++i)
      a[i] = mul<P>(a[i], inv);
  }
}
int capacity(int n) {
  int z = 1;
  while (z < 2 * n - 1)
    z *= 2;
  return z;
}
template <u32 P, u32 gen>
std::vector<u32> cyclic(const std::vector<i64> &a, const std::vector<i64> &b) {
  int n = int(a.size()), z = capacity(n);
  if (n != int(b.size()))
    throw std::logic_error("dimensions");
  std::vector<u32> x(z), y(z);
  for (int j = 0; j < n; ++j) {
    i64 v = a[j] % P, w = b[j] % P;
    x[j] = u32(v < 0 ? v + P : v);
    y[j] = u32(w < 0 ? w + P : w);
  }
  transform<P, gen>(x, false);
  transform<P, gen>(y, false);
  for (int j = 0; j < z; ++j)
    x[j] = mul<P>(x[j], y[j]);
  transform<P, gen>(x, true);
  for (int j = 0; j < n - 1; ++j) {
    u32 k = x[j] + x[j + n];
    x[j] = k >= P ? k - P : k;
  }
  x.resize(n);
  return x;
}
constexpr u32 m1 = 2013265921, m2 = 469762049;
std::vector<int> binarycorr(const std::vector<i64> &f) {
  auto b = f;
  std::reverse(b.begin() + 1, b.end());
  auto q = cyclic<m1, 31>(f, b);
  return std::vector<int>(q.begin(), q.end());
}
void prepare(const std::string &dir) {
  std::vector<int> inv(p), index(p, -1);
  inv[1] = 1;
  for (int i = 2; i < p; i++)
    inv[i] = p - i64(p / i) * inv[p % i] % p;
  const int bx = BASEX, by = BASEY;
  if ((i64(by) * by - i64(bx) * bx * bx - CURVEB) % p)
    throw std::logic_error("base point");
  int x = bx, y = by;
  std::vector<i64> f(r), xx(p);
  int visits = 0;
  for (int g = 1; g < r; g++) {
    if (!(y & 1)) {
      if (index[x] != -1)
        throw std::logic_error("parity");
      index[x] = g;
      xx[x] = 1;
      f[g] = 1;
      ++visits;
    }
    if (x == bx && (y + by) % p == 0) {
      if (g != r - 1)
        throw std::logic_error("order");
      break;
    }
    if (g == r - 1)
      throw std::logic_error("order");
    int slope = x == bx ? i64(3) * x % p * x % p * inv[2 * y % p] % p
                        : i64((y - by + p) % p) * inv[(x - bx + p) % p] % p;
    int z = (i64(slope) * slope - x - bx + 2 * p) % p;
    y = (i64(slope) * ((x - z + p) % p) - y + p) % p;
    x = z;
  }
  if (visits != (r - 1) / 2)
    throw std::logic_error("parity count");
  save(dir + "/index.bin", index);
  save(dir + "/xcounts.bin", binarycorr(xx));
  auto s = binarycorr(f);
  for (auto &v : s)
    v *= 2;
  save(dir + "/same.bin", s);
  std::cout << "field " << p << ", order " << r << ", even-parity points "
            << visits << "\n";
}
void scores(const std::string &dir, const std::string &name, int nbits) {
  int n = p - 1;
  auto hist = read<i64>(dir + "/" + name + ".bin", p);
  std::vector<i64> a(n), b(n);
  std::vector<int> ex(n);
  int g = 1;
  for (int j = 0; j < n; j++) {
    ex[j] = g;
    g = int(i64(g) * PRIMITIVE % p);
    if (g == 1 && j != n - 1)
      throw std::logic_error("generator");
  }
  for (int j = 0; j < n; j++) {
    a[(n - j) % n] = hist[ex[j]];
    if (ex[j] < T)
      b[j] = T - ex[j];
  }
  auto x = cyclic<m1, 31>(a, b);
  std::vector<i64> out(p);
  i64 max = 0;
  for (auto v : hist)
    max = std::max(max, std::abs(v));
  const i64 wt = i64(T) * (T - 1) / 2;
  if (nbits == 1) {
    if (max > i64(m1 / 2) / wt)
      throw std::logic_error("single residue range");
    for (int j = 0; j < n; j++)
      out[ex[j]] = x[j] > m1 / 2 ? i64(x[j]) - m1 : x[j];
  } else {
    if (max > (i64(m1) * m2 / 2) / wt)
      throw std::logic_error("CRT range");
    auto y = cyclic<m2, 3>(a, b);
    u32 inv = power<m2>(m1 % m2, m2 - 2);
    for (int j = 0; j < n; j++) {
      u32 k = mul<m2>((y[j] + m2 - x[j] % m2) % m2, inv);
      i64 v = x[j] + i64(m1) * k;
      if (v > i64(m1) * m2 / 2)
        v -= i64(m1) * m2;
      out[ex[j]] = v;
    }
  }
  for (int sample : {1, 11, 451, p / 2, p - 1}) {
    int j = sample % p;
    if (!j)
      continue;
    int step = power<p>(j, p - 2);
    i64 check = 0;
    for (int q = 1; q < T; q++)
      check += i64(T - q) * hist[i64(q) * step % p];
    if (check != out[j])
      throw std::logic_error("direct triangular sum");
  }
  save(dir + "/" + name + "_scores.bin", out);
}
int main(int argc, char **argv) {
  if (argc < 3)
    return 1;
  omp_set_num_threads(6);
  std::string op = argv[1], path = argv[2];
  if (op == "prepare")
    prepare(path);
  else if (op == "scores" && argc == 5)
    scores(path, argv[3], std::atoi(argv[4]));
  else if (op == "corr" && argc == 4) {
    std::string k = argv[3];
    auto f = read<i64>(path + "/" + k + ".bin", r);
    save(path + "/" + k + "_corr.bin", binarycorr(f));
  } else if (op == "cross" && argc == 6) {
    auto a = read<i64>(path + "/" + argv[3] + ".bin", r),
         b = read<i64>(path + "/" + argv[4] + ".bin", r);
    auto x = cyclic<m1, 31>(a, b), y = cyclic<m2, 3>(a, b);
    std::vector<i64> out(r);
    u32 inv = power<m2>(m1 % m2, m2 - 2);
    i64 mx = 0, count = 0;
    for (int i = 0; i < r; i++) {
      mx = std::max(mx, std::abs(a[i]));
      count += std::abs(b[i]);
    }
    if (double(mx) * count >= double(m1) * m2 / 2)
      throw std::logic_error("CRT range");
    for (int i = 0; i < r; i++) {
      u32 k = mul<m2>((y[i] + m2 - x[i] % m2) % m2, inv);
      i64 v = x[i] + i64(m1) * k;
      if (v > i64(m1) * m2 / 2)
        v -= i64(m1) * m2;
      out[i] = v;
    }
    save(path + "/" + argv[5] + ".bin", out);
  } else
    return 2;
}

// Exact binary lower and rational upper rank bounds for every saved two-block
// hole.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>
using std::vector;
using Word = uint64_t;
using Eq = std::array<int, 4>;

struct Components {
  vector<int> parent;
  int count;
  explicit Components(int n) : parent(n), count(n) {
    std::iota(parent.begin(), parent.end(), 0);
  }
  int root(int x) {
    while (parent[x] != x) {
      parent[x] = parent[parent[x]];
      x = parent[x];
    }
    return x;
  }
  void join(int x, int y) {
    x = root(x);
    y = root(y);
    if (x != y) {
      parent[y] = x;
      --count;
    }
  }
};

struct Pairs {
  int r;
  vector<int> a, b, start;
  vector<uint32_t> pairs;
  vector<int> holes;
  explicit Pairs(const char *file) {
    std::ifstream in(file);
    int na, nb;
    if (!(in >> r >> na >> nb) || r < 2 || na < 1 || nb < 1 || nb >= 65536 ||
        r > std::numeric_limits<int>::max() / 2)
      throw std::runtime_error("invalid masks");
    a.resize(na);
    b.resize(nb);
    for (auto *block : {&a, &b})
      for (auto &x : *block)
        if (!(in >> x) || x < 0 || x >= r)
          throw std::runtime_error("invalid group label");
    int a0 = a[0], b0 = b[0];
    for (auto &x : a)
      x = (x - a0 + r) % r;
    for (auto &x : b)
      x = (x - b0 + r) % r;
    start.assign(r + 1, 0);
    for (int x = 0; x < nb; x++)
      for (int y = x; y < nb; y++)
        ++start[sum(x, y) + 1];
    std::partial_sum(start.begin(), start.end(), start.begin());
    pairs.resize(start.back());
    vector<int> next = start;
    for (int x = 0; x < nb; x++)
      for (int y = x; y < nb; y++)
        pairs[next[sum(x, y)]++] = (uint32_t(x) << 16) | uint32_t(y);
    for (int p = 1; p < r; p++)
      if (start[p] == start[p + 1])
        holes.push_back(p);
    // Verifies that the shortest covering suffix has three slots.
    for (int p : holes) {
      bool found = false;
      for (int x : a) {
        int u = diff(p, x);
        if (start[u] < start[u + 1]) {
          found = true;
          break;
        }
      }
      if (!found)
        throw std::runtime_error("three-slot hole");
    }
  }
  int sum(int i, int j) const {
    int z = b[i] + b[j];
    return z >= r ? z - r : z;
  }
  int diff(int p, int x) const {
    int z = p - x;
    return z < 0 ? z + r : z;
  }
};

// The sparse equations say f(x)+f(y)=f(u)+f(v). If an equation has just
// one unknown in characteristic two, record a substitution. When no such
// equation is found, introduce additional free variables. The remaining
// elimination is on the free parameters only and uses the original equations.
int binary_rank(const vector<Eq> &eqs, int n, int upper) {
  vector<char> known(n);
  vector<int> free;
  vector<std::array<int, 4>> steps;
  known[0] = 1;
  int count = 1;
  while (count < n) {
    int before = count;
    for (const Eq &e : eqs) {
      int unknown = -1, pos = -1;
      for (int j = 0; j < 4; j++)
        if (!known[e[j]]) {
          if (unknown != -1) {
            pos = -1;
            break;
          }
          unknown = e[j];
          pos = j;
        }
      if (pos == -1)
        continue;
      steps.push_back(
          {unknown, e[(pos + 1) % 4], e[(pos + 2) % 4], e[(pos + 3) % 4]});
      known[unknown] = 1;
      ++count;
    }
    if (count == before) {
      const int batch =
          free.empty() ? std::max(1, n / 10) : std::max(1, n / 100);
      int added = 0;
      for (int v = 1; v < n && added < batch; v++)
        if (!known[v]) {
          known[v] = 1;
          free.push_back(v);
          ++added;
          ++count;
        }
    }
  }
  const int nf = int(free.size()), words = (nf + 63) / 64;
  const int solved = int(steps.size());
  if (!words)
    return solved;
  vector<Word> expr(size_t(n) * words), basis(size_t(nf) * words), work(words);
  vector<char> used(nf);
  auto row = [&](int x) { return expr.data() + size_t(x) * words; };
  for (int i = 0; i < nf; i++)
    row(free[i])[i / 64] |= Word(1) << (i % 64);
  for (auto st : steps) {
    auto dest = row(st[0]), x = row(st[1]), y = row(st[2]), z = row(st[3]);
    for (int i = 0; i < words; i++)
      dest[i] = x[i] ^ y[i] ^ z[i];
  }
  int rank = solved;
  for (const auto &e : eqs) {
    auto x = row(e[0]), y = row(e[1]), z = row(e[2]), v = row(e[3]);
    for (int i = 0; i < words; i++)
      work[i] = x[i] ^ y[i] ^ z[i] ^ v[i];
    for (int i = words - 1; i >= 0; i--) {
      bool inserted = false;
      while (work[i]) {
        int p = i * 64 + 63 - std::countl_zero(work[i]);
        auto pivot = basis.data() + size_t(p) * words;
        if (!used[p]) {
          used[p] = 1;
          std::copy_n(work.data(), i + 1, pivot);
          ++rank;
          inserted = true;
          break;
        }
        for (int j = 0; j <= i; j++)
          work[j] ^= pivot[j];
      }
      if (inserted)
        break;
    }
    if (rank == upper)
      break;
  }
  return rank;
}

std::array<int, 5> measure(const Pairs &data, int p) {
  const int n = int(data.b.size());
  Components comps(n);
  vector<Eq> eqs;
  eqs.reserve(8 * data.a.size());
  int missing = 0, raw = 0;
  for (size_t j = 1; j < data.a.size(); j++) {
    int s = data.diff(p, data.a[j]);
    int lo = data.start[s], hi = data.start[s + 1];
    if (lo == hi) {
      ++missing;
      continue;
    }
    raw += hi - lo;
    auto ref = data.pairs[lo];
    int u = int(ref >> 16), v = int(ref & 65535);
    for (int i = lo + 1; i < hi; i++) {
      auto pair = data.pairs[i];
      int x = int(pair >> 16), y = int(pair & 65535);
      eqs.push_back({u, v, x, y});
      comps.join(u, v);
      comps.join(u, x);
      comps.join(u, y);
    }
  }
  int upper = n - comps.count;
  return {p, missing, raw, binary_rank(eqs, n, upper), upper};
}

int main(int argc, char **argv) {
  if (argc < 2)
    return 1;
  Pairs data(argv[1]);
  int nh = int(data.holes.size());
  if (argc == 3)
    nh = std::min(nh, std::stoi(argv[2]));
  vector<std::array<int, 5>> out(nh);
  omp_set_num_threads(5);
#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < nh; i++)
    out[i] = measure(data, data.holes[i]);
  for (auto line : out)
    std::cout << line[0] << ' ' << line[1] << ' ' << line[2] << ' ' << line[3]
              << ' ' << line[4] << '\n';
}

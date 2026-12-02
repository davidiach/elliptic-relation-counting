// Check a sufficient obstruction on a native prefix of the unmodified
// left-first family.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <intrin.h>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using std::vector;
using u64 = uint64_t;
int mod(int x, int r) {
  x %= r;
  return x < 0 ? x + r : x;
}
struct XorBasis {
  int n, words, rank = 0;
  vector<u64> piv, work;
  vector<char> used;
  XorBasis(int n)
      : n(n), words((n + 63) / 64), piv(size_t(n) * words), work(words),
        used(n) {}
  void add(int a, int b, int c, int d) {
    std::fill(work.begin(), work.end(), 0);
    for (int i : {a, b, c, d})
      work[i >> 6] ^= u64(1) << (i & 63);
    for (int k = words - 1; k >= 0; k--) {
      while (work[k]) {
        unsigned long bit;
        _BitScanReverse64(&bit, work[k]);
        int at = k * 64 + int(bit);
        u64 *row = piv.data() + size_t(at) * words;
        if (!used[at]) {
          std::copy_n(work.data(), k + 1, row);
          used[at] = 1;
          rank++;
          return;
        }
        for (int l = 0; l <= k; l++)
          work[l] ^= row[l];
      }
    }
  }
};
int mode(const vector<int> &v, int r) {
  vector<int> h(r);
  int mx = 0;
  for (int x : v)
    mx = std::max(mx, ++h[x]);
  return mx;
}
int main(int argc, char **argv) {
  if (argc < 2)
    return 1;
  std::ifstream in(argv[1]);
  int r, na, nb;
  in >> r >> na >> nb;
  if (!in)
    return 1;
  vector<int> A(na), B(nb), id(r, -1);
  for (auto &a : A)
    in >> a;
  for (int j = 0; j < nb; j++) {
    in >> B[j];
    id[B[j]] = j;
  }
  vector<int> earliest(r, na);
  vector<char> sumBB(r);
  for (int j = na - 1; j >= 0; j--)
    for (int b : B) {
      int w = A[j] + b;
      earliest[w >= r ? w - r : w] = j;
    }
  for (int i = 0; i < nb; i++)
    for (int j = 0; j <= i; j++) {
      int w = B[i] + B[j];
      sumBB[w >= r ? w - r : w] = 1;
    }
  auto getpair = [&](int t) {
    for (int i = 0; i < nb; i++) {
      int j = id[mod(t - B[i], r)];
      if (j >= i)
        return std::array<int, 2>{i, j};
    }
    throw std::logic_error("absent center");
  };
  vector<int> zs(r);
  std::iota(zs.begin(), zs.end(), 0);
  std::sort(zs.begin(), zs.end(), [&](int x, int y) {
    if (earliest[x] != earliest[y])
      return earliest[x] > earliest[y];
    return x < y;
  });
  int tries = 0;
  for (int z : zs) {
    int J = earliest[z], gen = mod(z - A[0] - B[0], r);
    if (!gen || J < 2)
      continue;
    int base = mod(z + B[0], r);
    bool eligible = true;
    if (!sumBB[mod(base - A[0], r)] || !sumBB[mod(base - A[1], r)])
      continue;
    for (int b : B)
      if (b != B[0] && earliest[mod(base - b, r)] >= J) {
        eligible = false;
        break;
      }
    if (!eligible)
      continue;
    int firstDelta = mod(A[1] - A[0], r);
    for (int a : A)
      if (!sumBB[mod(base - a, r)] && !sumBB[mod(base - firstDelta - a, r)]) {
        eligible = false;
        break;
      }
    if (!eligible)
      continue;
    XorBasis space(nb);
    int processed = 0;
    for (int j = 0; j < J && space.rank < nb - 2; j++) {
      int t = mod(base - A[j], r);
      int bx = -1, by = -1;
      for (int x = 0; x < nb; x++) {
        int y = id[mod(t - B[x], r)];
        if (y < x)
          continue;
        if (!x || !y)
          throw std::logic_error("reference in prefix");
        if (bx < 0) {
          bx = x;
          by = y;
        } else
          space.add(x, y, bx, by);
      }
      processed = j + 1;
    }
    ++tries;
    std::cerr << "sum " << z << " prefix " << J << " binary contrast rank "
              << space.rank << " / " << nb - 2 << std::endl;
    if (space.rank < nb - 2) {
      if (tries >= 100)
        return 2;
      continue;
    }
    vector<int> ua(na, -1), ub(nb);
    for (int b = 1; b < nb; b++)
      ub[b] = mod(2 * (B[b] - B[0]) - gen, r);
    int pre = 0, one = 0, two = 0;
    for (int j = 0; j < J; j++)
      if (sumBB[mod(base - A[j], r)]) {
        ua[j] = mod(2 * (A[j] - A[0]), r);
        pre++;
      }
    for (int j = J; j < na; j++)
      if (sumBB[mod(base - A[j], r)]) {
        auto xy = getpair(mod(base - A[j], r));
        ua[j] = mod(-ub[xy[0]] - ub[xy[1]], r);
        one++;
      }
    if (ua[0] != 0 || ua[1] < 0)
      throw std::logic_error("anchor");
    for (int j = 0; j < na; j++)
      if (ua[j] < 0) {
        auto xy = getpair(mod(base - firstDelta - A[j], r));
        ua[j] = mod(-ua[1] - ub[xy[0]] - ub[xy[1]], r);
        two++;
      }
    // Directly check the assigned scores against every allowed raw prefix row.
    long long raw = 0;
    for (int j = 0; j < J; j++) {
      int t = mod(base - A[j], r);
      for (int x = 0; x < nb; x++) {
        int y = id[mod(t - B[x], r)];
        if (y < x)
          continue;
        if (mod(ua[j] + ub[x] + ub[y], r))
          throw std::logic_error("raw score");
        raw++;
      }
    }
    std::cout << "{\"order\":" << r << ",\"generator_index\":" << gen
              << ",\"z\":" << z << ",\"prefix_length\":" << J
              << ",\"mask_sizes\":[" << na << "," << nb
              << "],\"binary_contrast_rank\":" << space.rank
              << ",\"centers_examined_for_rank\":" << processed
              << ",\"active_first_labels\":" << pre
              << ",\"later_unit_pivots\":[" << one << "," << two
              << "],\"prefix_rows_checked\":" << raw << ",\"scalar_modes\":["
              << mode(ua, r) << "," << mode(ub, r)
              << "],\"full_dimension\":" << na + nb - 2 << "}\n";
    return 0;
  }
  return 2;
}

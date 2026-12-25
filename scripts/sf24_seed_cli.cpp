// Thin command-line wrapper around the generic SF24 greedy implementation
// shipped with "Utilizing Circulant Structure to Optimize the Implementations
// of Linear Layers".  The linked greedy.cpp/matrix.cpp files are GPLv3.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

#include "greedy.h"

using Layers = std::vector<std::vector<Op>>;

static Matrix<int> read_matrix(const std::string &path) {
  std::ifstream in(path);
  int one = 0, rows = 0, cols = 0;
  if (!(in >> one >> rows >> cols) || one != 1 || rows != cols) {
    throw std::runtime_error("invalid bp-format square matrix: " + path);
  }
  Matrix<int> matrix(rows, std::vector<int>(cols));
  for (auto &row : matrix)
    for (auto &value : row)
      if (!(in >> value)) throw std::runtime_error("truncated matrix: " + path);
  return matrix;
}

static std::pair<int, int> measure(const Layers &layers) {
  int gates = 0;
  for (const auto &layer : layers) gates += static_cast<int>(layer.size());
  return {static_cast<int>(layers.size()), gates};
}

static std::vector<uint64_t> packed_rows(const Matrix<int> &matrix) {
  std::vector<uint64_t> rows(matrix.size(), 0);
  for (size_t row = 0; row < matrix.size(); ++row)
    for (size_t col = 0; col < matrix.size(); ++col)
      if (matrix[row][col]) rows[row] |= uint64_t{1} << col;
  return rows;
}

static std::vector<uint64_t> apply_layers(int n, const Layers &layers) {
  std::vector<uint64_t> state(n);
  for (int i = 0; i < n; ++i) state[i] = uint64_t{1} << i;
  for (const auto &layer : layers) {
    uint64_t used = 0;
    for (const auto &[src, dst, type] : layer) {
      (void)type;
      const uint64_t mask = (uint64_t{1} << src) | (uint64_t{1} << dst);
      if (src == dst || (used & mask)) throw std::runtime_error("non-matching layer");
      used |= mask;
      state[dst] ^= state[src];
    }
  }
  return state;
}

static std::vector<int> output_permutation(const std::vector<uint64_t> &actual,
                                           const std::vector<uint64_t> &target) {
  std::unordered_map<uint64_t, std::vector<int>> positions;
  for (int i = 0; i < static_cast<int>(target.size()); ++i)
    positions[target[i]].push_back(i);
  std::vector<int> permutation;
  for (auto row : actual) {
    auto it = positions.find(row);
    if (it == positions.end() || it->second.empty())
      throw std::runtime_error("SF24 result is not an output permutation of target");
    permutation.push_back(it->second.back());
    it->second.pop_back();
  }
  return permutation;
}

int main(int argc, char **argv) {
  if (argc < 3 || argc > 8) {
    std::cerr << "usage: " << argv[0]
              << " MATRIX OUT_LAYERS [TRIALS=10000] [SEED=1]"
                 " [DEPTH_LIMIT=100] [SIZE_LIMIT=400] [SECONDS=0]\n";
    return 2;
  }
  try {
    const auto matrix_raw = read_matrix(argv[1]);
    const Mat matrix(matrix_raw);
    const int trials = argc > 3 ? std::stoi(argv[3]) : 10000;
    const unsigned seed = argc > 4 ? static_cast<unsigned>(std::stoul(argv[4])) : 1;
    const int depth_limit = argc > 5 ? std::stoi(argv[5]) : 100;
    const int size_limit = argc > 6 ? std::stoi(argv[6]) : 400;
    const double seconds = argc > 7 ? std::stod(argv[7]) : 0.0;
    srand(seed);

    Layers best;
    std::pair<int, int> best_measure{depth_limit + 1, size_limit + 1};
    const auto start = std::chrono::steady_clock::now();
    int completed = 0;
    for (int trial = 0; trial < trials; ++trial) {
      if (seconds > 0 && trial > 0) {
        const double elapsed = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - start).count();
        if (elapsed >= seconds) break;
      }
      auto result = AsiaCrypt24::greedy(matrix, depth_limit, size_limit);
      ++completed;
      if (!result) continue;
      auto current = measure(*result);
      if (current < best_measure) {
        best = std::move(*result);
        best_measure = current;
      }
    }
    if (best.empty()) {
      std::cerr << "no SF24 witness found after " << completed << " trials\n";
      return 1;
    }

    const auto actual = apply_layers(static_cast<int>(matrix_raw.size()), best);
    const auto permutation = output_permutation(actual, packed_rows(matrix_raw));
    std::ofstream out(argv[2]);
    for (const auto &layer : best) {
      for (const auto &[src, dst, type] : layer) {
        (void)type;
        out << src << ' ' << dst << ' ';
      }
      out << '\n';
    }
    out << "CNOT: " << best_measure.second << " depth: " << best_measure.first << '\n';

    std::cout << "trials=" << completed << " depth=" << best_measure.first
              << " CNOT=" << best_measure.second << " output_permutation=";
    for (size_t i = 0; i < permutation.size(); ++i)
      std::cout << (i ? "," : "") << permutation[i];
    std::cout << '\n';
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "error: " << error.what() << '\n';
    return 1;
  }
}

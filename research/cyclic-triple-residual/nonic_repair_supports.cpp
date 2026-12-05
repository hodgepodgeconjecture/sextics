// Projective Macaulay tests on all four- and five-field coordinate supports.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int prime = 101;
using Row = std::vector<unsigned>;
using Matrix = std::vector<Row>;

class Basis {
public:
    explicit Basis(int width) : active(width), pivots(width * width), work(width) {
        inverse[1] = 1;
        for (int i = 2; i < prime; ++i)
            inverse[i] = prime - (prime / i) * inverse[prime % i] % prime;
    }

    void clear() {
        std::fill(active.begin(), active.end(), false);
        rank = 0;
    }

    void insert() {
        const int width = work.size();
        for (int j = 0; j < width; ++j) {
            unsigned a = work[j] % prime;
            if (!a) continue;
            auto pivot = pivots.data() + j * width;
            if (!active[j]) {
                for (int k = j; k < width; ++k)
                    pivot[k-j] = (work[k] % prime) * inverse[a] % prime;
                active[j] = true;
                ++rank;
                return;
            }
            for (int k = j + 1; k < width; ++k)
                work[k] += (prime - a) * pivot[k - j];
        }
    }

    std::vector<bool> active;
    std::vector<uint8_t> pivots;
    Row work;
    int rank = 0;

private:
    std::array<unsigned, prime> inverse{};
};

void terms(int variables, int degree, int first, int exponent, std::vector<int>& result) {
    // Three bits per exponent suffice through degree five.
    if (!degree) {
        result.push_back(exponent);
        return;
    }
    for (int i = first; i < variables; ++i)
        terms(variables, degree - 1, i, exponent + (1 << (3 * i)), result);
}

struct Products {
    std::vector<std::vector<int>> columns;
    int width;
    Products(int variables, int degree) {
        std::vector<int> monomials, multipliers, pairs;
        terms(variables, degree, 0, 0, monomials);
        terms(variables, degree - 2, 0, 0, multipliers);
        terms(variables, 2, 0, 0, pairs);
        width = monomials.size();
        std::vector<int> index(*std::max_element(monomials.begin(), monomials.end()) + 1);
        for (int i = 0; i < width; ++i) index[monomials[i]] = i;
        for (int m : multipliers) {
            columns.emplace_back();
            for (int q : pairs) columns.back().push_back(index[m + q]);
        }
    }
};

class Census {
public:
    Census(int size, const Matrix& coefficients)
        : variables(size + 1), forms(coefficients), columns(variables * (variables + 1) / 2),
          quadrics(columns.size()) {
        for (int d = 3; d <= 5; ++d) {
            products.emplace_back(variables, d);
            multiples.emplace_back(products.back().width);
        }
    }

    void enumerate(int start = 1) {
        if (int(support.size()) == variables) {
            ++counts[test()];
            return;
        }
        for (int i = start; i <= 60 - variables + int(support.size()); ++i) {
            support.push_back(i);
            enumerate(i + 1);
            support.pop_back();
        }
    }

    std::array<uint64_t, 6> counts{};

private:
    int test() {
        int k = 0;
        for (int i = 0; i < variables; ++i) {
            for (int j = i; j < variables; ++j) {
                int a = support[i], b = support[j];
                columns[k++] = 60 * a - a * (a - 1) / 2 + b - a;
            }
        }
        quadrics.clear();
        for (const auto& row : forms) {
            for (size_t i = 0; i < columns.size(); ++i) quadrics.work[i] = row[columns[i]];
            quadrics.insert();
            if (quadrics.rank == int(columns.size())) return 2;
        }
        for (int d = 3; d <= 5; ++d) {
            auto& space = multiples[d - 3];
            space.clear();
            for (const auto& shift : products[d - 3].columns) {
                for (size_t i = 0; i < columns.size(); ++i) {
                    if (!quadrics.active[i]) continue;
                    std::fill(space.work.begin(), space.work.end(), 0);
                    for (size_t j = i; j < columns.size(); ++j)
                        space.work[shift[j]] = quadrics.pivots[i * columns.size() + j - i];
                    space.insert();
                    if (space.rank == int(space.work.size())) return d;
                }
            }
        }
        return 0;
    }

    int variables;
    const Matrix& forms;
    std::vector<int> support{0}, columns;
    Basis quadrics;
    std::vector<Products> products;
    std::vector<Basis> multiples;
};

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    std::ifstream file(argv[1]);
    Matrix forms(21, Row(1830));
    for (auto& row : forms)
        for (auto& c : row)
            if (!(file >> c) || c >= prime) throw std::runtime_error("invalid quadratic form");
    int size = std::stoi(argv[2]);
    if (size != 4 && size != 5) return 2;
    Census census(size, forms);
    census.enumerate();
    for (auto count : census.counts) std::cout << count << ' ';
    std::cout << '\n';
}

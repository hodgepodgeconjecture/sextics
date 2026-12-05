// Reduce the integral row matrix modulo two, then append divided columns
// from a reproducible sample of its binary right kernel.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Index = std::uint32_t;

struct Pivot {
    std::vector<Word> values;
    std::vector<std::uint16_t> positions;
    int first = 0;

    void store(const std::vector<Word>& row, int top) {
        auto begin = std::find_if(row.begin(), row.begin() + top + 1,
                                  [](Word word) { return word != 0; });
        first = static_cast<int>(begin - row.begin());
        int count = std::count_if(begin, row.begin() + top + 1,
                                  [](Word word) { return word != 0; });
        if (2 * count >= top - first + 1) {
            values.assign(begin, row.begin() + top + 1);
            return;
        }
        positions.reserve(count);
        values.reserve(count);
        for (int i = first; i <= top; ++i) {
            if (row[i]) {
                positions.push_back(static_cast<std::uint16_t>(i));
                values.push_back(row[i]);
            }
        }
    }

    void subtract(std::vector<Word>& row) const {
        if (positions.empty()) {
            Word* target = row.data() + first;
            for (std::size_t i = 0; i < values.size(); ++i)
                target[i] ^= values[i];
        } else {
            for (std::size_t i = 0; i < positions.size(); ++i)
                row[positions[i]] ^= values[i];
        }
    }
};

void read_indices(std::ifstream& input, Index* target, std::size_t count) {
    if (count && !input.read(reinterpret_cast<char*>(target), count * sizeof(Index)))
        throw std::runtime_error("Incomplete matrix");
}

constexpr Index absent = std::numeric_limits<Index>::max();
constexpr int probe_words = 12;
using Probes = std::array<Word, probe_words>;

void add(Probes& target, const Probes& source) {
    for (int j = 0; j < probe_words; ++j) target[j] ^= source[j];
}

void read_row(std::ifstream& input, Index columns, std::vector<Index>& entries) {
    Index length;
    read_indices(input, &length, 1);
    if (length > columns) throw std::runtime_error("Invalid row length");
    entries.resize(length);
    read_indices(input, entries.data(), length);
    for (Index entry : entries)
        if (entry / 4 >= columns || entry % 4 == 0)
            throw std::runtime_error("Invalid encoded coefficient");
}

void write_indices(std::ofstream& output, const Index* source, std::size_t count) {
    if (count && !output.write(reinterpret_cast<const char*>(source), count * sizeof(Index)))
        throw std::runtime_error("Failed to save elimination operations");
}

Index build_pivots(std::ifstream& input, Index rows, std::vector<Pivot>& pivots,
                   std::ofstream& operations) {
    Index columns = static_cast<Index>(pivots.size());
    std::vector<Word> row((columns + 63) / 64);
    std::vector<Index> entries, used;
    Index rank = 0;
    for (Index r = 0; r < rows; ++r) {
        read_row(input, columns, entries);
        std::fill(row.begin(), row.end(), 0);
        int top = -1;
        for (Index entry : entries) {
            if (!(entry & 1)) continue;
            Index col = entry / 4;
            int block = static_cast<int>(col / 64);
            row[block] ^= Word(1) << (col % 64);
            top = std::max(top, block);
        }
        used.clear();
        Index new_pivot = absent;
        while (top >= 0) {
            if (row[top] == 0) {
                --top;
                continue;
            }
            Index col = 64 * top + 63 - std::countl_zero(row[top]);
            auto& pivot = pivots[col];
            if (pivot.values.empty()) {
                pivot.store(row, top);
                new_pivot = col;
                ++rank;
                break;
            }
            used.push_back(col);
            pivot.subtract(row);
        }
        Index count = static_cast<Index>(used.size());
        write_indices(operations, &new_pivot, 1);
        write_indices(operations, &count, 1);
        write_indices(operations, used.data(), used.size());
    }
    if (input.peek() != std::ifstream::traits_type::eof())
        throw std::runtime_error("Unexpected trailing matrix data");
    return rank;
}

std::vector<Probes> kernel_probes(const std::vector<Pivot>& pivots) {
    std::mt19937_64 generator(350032);
    std::vector<Probes> probes(pivots.size());
    for (Index col = 0; col < pivots.size(); ++col) {
        const auto& pivot = pivots[col];
        auto& value = probes[col];
        if (pivot.values.empty()) {
            // Fixed random free coordinates choose candidates. Every kernel
            // equation is subsequently checked on every input row.
            for (auto& bits : value) bits = generator();
            continue;
        }
        for (std::size_t k = 0; k < pivot.values.size(); ++k) {
            Index block = pivot.positions.empty() ? static_cast<Index>(pivot.first + k) : pivot.positions[k];
            Word bits = pivot.values[k];
            if (block == col / 64) bits ^= Word(1) << (col % 64);
            while (bits) {
                Index other = 64 * block + std::countr_zero(bits);
                if (other >= col) throw std::runtime_error("Pivot order mismatch");
                add(value, probes[other]);
                bits &= bits - 1;
            }
        }
    }
    return probes;
}

Probes divided_values(const std::vector<Index>& entries, const std::vector<Probes>& probes) {
    // Bit-sliced addition modulo four evaluates all probes at once.
    Probes low{}, high{};
    for (Index entry : entries) {
        const auto& term = probes[entry / 4];
        if (entry & 1) {
            for (int j = 0; j < probe_words; ++j) {
                high[j] ^= low[j] & term[j];
                low[j] ^= term[j];
            }
        }
        if (entry & 2) add(high, term);
    }
    if (low != Probes{}) throw std::runtime_error("Probe failed the binary kernel check");
    return high;
}

bool insert_residue(std::vector<Probes>& pivots, Probes row) {
    for (int block = probe_words - 1; block >= 0; --block) {
        while (row[block]) {
            int col = 64 * block + 63 - std::countl_zero(row[block]);
            if (!pivots[col][block]) {
                pivots[col] = row;
                return true;
            }
            add(row, pivots[col]);
        }
    }
    return false;
}

Index lifted_increment(std::ifstream& input, Index rows, const std::vector<Probes>& probes,
                       std::ifstream& operations) {
    Index columns = static_cast<Index>(probes.size());
    std::vector<Probes> pivot_values(columns), residues(64 * probe_words);
    std::vector<Index> entries, used;
    Index increment = 0;
    for (Index r = 0; r < rows; ++r) {
        read_row(input, columns, entries);
        Probes value = divided_values(entries, probes);
        Index pivot, count;
        read_indices(operations, &pivot, 1);
        read_indices(operations, &count, 1);
        if (count > columns || (pivot != absent && pivot >= columns))
            throw std::runtime_error("Invalid elimination operations");
        used.resize(count);
        read_indices(operations, used.data(), count);
        for (Index j : used) {
            if (j >= columns) throw std::runtime_error("Invalid elimination pivot");
            add(value, pivot_values[j]);
        }
        if (pivot == absent)
            increment += insert_residue(residues, value);
        else
            pivot_values[pivot] = value;
    }
    if (operations.peek() != std::ifstream::traits_type::eof())
        throw std::runtime_error("Unexpected trailing elimination data");
    return increment;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    try {
        std::ifstream input(argv[1], std::ios::binary);
        Index columns, rows;
        read_indices(input, &columns, 1);
        read_indices(input, &rows, 1);
        constexpr Index max_columns = (Index(std::numeric_limits<std::uint16_t>::max()) + 1) * 64;
        if (columns > max_columns) throw std::runtime_error("Matrix exceeds the pivot index range");
        auto beginning = input.tellg();
        Index rank;
        std::vector<Probes> probes;
        {
            std::vector<Pivot> pivots(columns);
            std::ofstream output(argv[2], std::ios::binary);
            rank = build_pivots(input, rows, pivots, output);
            output.close();
            if (!output) throw std::runtime_error("Failed to finish elimination file");
            probes = kernel_probes(pivots);
        }
        input.clear();
        input.seekg(beginning);
        std::ifstream operations(argv[2], std::ios::binary);
        Index increment = lifted_increment(input, rows, probes, operations);
        std::cout << rank << ' ' << rank + increment << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

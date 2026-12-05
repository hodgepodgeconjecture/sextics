// Read sparse columns over a prime field. Each column stores its size followed
// by (row * prime + coefficient) entries, all in native uint32_t format.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    std::ifstream input(argv[1], std::ios::binary);
    uint32_t header[3];
    if (!input.read(reinterpret_cast<char*>(header), sizeof(header))) return 2;
    const auto [width, prime, target] = header;
    if (width > 10000 || (prime != 5 && prime != 101) || target > width) return 3;
    std::vector<std::vector<uint8_t>> pivots(width);
    std::vector<unsigned> row(width), inverse(prime);
    for (unsigned i = 1; i < prime; ++i)
        for (unsigned j = 1; j < prime; ++j)
            if (i * j % prime == 1) inverse[i] = j;

    unsigned rank = 0;
    uint32_t size;
    while (rank < target && input.read(reinterpret_cast<char*>(&size), sizeof(size))) {
        if (size > width) return 4;
        std::fill(row.begin(), row.end(), 0);
        for (unsigned i = 0; i < size; ++i) {
            uint32_t entry;
            if (!input.read(reinterpret_cast<char*>(&entry), sizeof(entry))) return 5;
            if (entry / prime >= width) return 6;
            row[entry / prime] = entry % prime;
        }
        for (unsigned j = 0; j < width; ++j) {
            unsigned a = row[j] % prime;
            if (!a) continue;
            auto& pivot = pivots[j];
            if (pivot.empty()) {
                pivot.resize(width - j);
                for (unsigned k = j; k < width; ++k)
                    pivot[k-j] = (row[k] % prime) * inverse[a] % prime;
                ++rank;
                break;
            }
            // At most width additions, each less than prime^2.
            for (unsigned k = j + 1; k < width; ++k)
                row[k] += (prime - a) * pivot[k-j];
        }
    }
    std::cout << rank << '\n';
}

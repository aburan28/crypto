// Differential tests for RetiredCoder's GPLv3 host DP database.
// Compile this same trace against the reference and optimized utils.cpp.
#include <array>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "utils.h"

using Rec = std::array<u8, 35>;
using Clock = std::chrono::steady_clock;
static void require(bool condition) {
    if (!condition) throw std::runtime_error("host database invariant failed");
}
static Rec record(u32 id, bool clustered = false) {
    Rec r{};
    u32 prefix = clustered ? 0x12abcd : (id * 0x9e3779u) & 0xffffffu;
    r[0] = prefix >> 16; r[1] = prefix >> 8; r[2] = prefix;
    for (int i = 0; i < 4; ++i) r[3+i] = id >> (24-8*i);
    for (int i = 7; i < 35; ++i) r[i] = (id * 31 + i * 17) & 255;
    return r;
}
static void check_shifts() {
    u64 low = 0x123456789abcdef0ull, high = 0xfedcba9876543210ull;
    for (int s = 0; s < 256; ++s) {
        unsigned n = s & 63;
        u64 right = n ? (low >> n) | (high << (64-n)) : low;
        u64 left = n ? (high << n) | (low >> (64-n)) : high;
        require(__shiftright128(low, high, s) == right);
        require(__shiftleft128(low, high, s) == left);
    }
}
static void check(const char* path) {
    check_shifts();
    auto db = std::make_unique<TFastBase>();
    require(db->GetBlockCnt() == 0);
    std::vector<Rec> rows;
    for (u32 i = 0; i < 4096; ++i) rows.push_back(record(i, i % 3 == 0));
    // Reverse insertion exercises sorted insertion and collisions within buckets.
    for (size_t i = rows.size(); i-- > 0;) require(!db->FindOrAddDataBlock(rows[i].data()));
    require(db->GetBlockCnt() == rows.size());
    for (auto& row : rows) {
        auto found = db->FindOrAddDataBlock(row.data());
        require(found && std::memcmp(found, row.data()+3, 32) == 0);
    }
    require(db->GetBlockCnt() == rows.size());
    auto missing = record(999999);
    require(!db->FindDataBlock(missing.data()));
    db->Header[0] = 139;
    require(db->SaveToFile(const_cast<char*>(path)));
    db->Clear(); db->Clear();
    require(db->GetBlockCnt() == 0);
    for (auto& row : rows) require(!db->FindDataBlock(row.data()));
    require(db->LoadFromFile(const_cast<char*>(path)));
    require(db->GetBlockCnt() == rows.size() && db->Header[0] == 139);
    for (auto& row : rows) {
        auto found = db->FindDataBlock(row.data());
        require(found && std::memcmp(found, row.data()+3, 32) == 0);
    }
    db->Clear();
    // A 16-bit bucket count must saturate without corrupting the total.
    for (u32 i = 0; i < 65535; ++i) {
        auto r = record(i, true);
        require(db->AddDataBlock(r.data()));
    }
    auto overflow = record(65535, true);
    require(!db->AddDataBlock(overflow.data()));
    require(db->GetBlockCnt() == 65535);
    db->Clear();
    require(db->GetBlockCnt() == 0);
    std::cout << "{\"status\":\"passed\",\"records\":4096,\"saturation\":65535}\n";
}
static void load(const char* path) {
    auto db = std::make_unique<TFastBase>();
    require(db->LoadFromFile(const_cast<char*>(path)));
    require(db->GetBlockCnt() == 4096);
    for (u32 i = 0; i < 4096; ++i) {
        auto row = record(i, i % 3 == 0);
        auto found = db->FindDataBlock(row.data());
        require(found && std::memcmp(found, row.data()+3, 32) == 0);
    }
    std::cout << "{\"status\":\"passed\",\"cross_load\":4096}\n";
}
static void truncated(const char* path) {
    auto db = std::make_unique<TFastBase>();
    // Prefix-zero ensures truncation can occur after an occupied bucket was allocated.
    auto row = record(0);
    require(db->AddDataBlock(row.data()));
    require(!db->LoadFromFile(const_cast<char*>(path)));
    require(db->GetBlockCnt() == 0);
    require(!db->FindDataBlock(row.data()));
    std::cout << "{\"status\":\"passed\",\"truncated_rejected\":true}\n";
}
static double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}
static void bench(u32 count) {
    auto db = std::make_unique<TFastBase>();
    auto began = Clock::now();
    for (u32 i = 0; i < count; ++i) {
        auto row = record(i);
        require(!db->FindOrAddDataBlock(row.data()));
    }
    double insert = seconds(began);
    began = Clock::now();
    volatile u64 sink = 0;
    for (int i = 0; i < 16; ++i) sink += db->GetBlockCnt();
    double counting = seconds(began);
    require(sink == (u64)count*16);
    began = Clock::now();
    db->Clear();
    double clear = seconds(began);
    require(db->GetBlockCnt() == 0);
    std::cout.precision(12);
    std::cout << "{\"status\":\"passed\",\"records\":" << count
              << ",\"insert_seconds\":" << insert << ",\"count_seconds\":" << counting
              << ",\"clear_seconds\":" << clear << "}\n";
}
int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: host-test check|load|truncated|bench ARG");
        std::string mode = argv[1];
        if (mode == "check") check(argv[2]);
        else if (mode == "load") load(argv[2]);
        else if (mode == "truncated") truncated(argv[2]);
        else if (mode == "bench") bench(std::stoul(argv[2]));
        else throw std::runtime_error("unknown mode");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

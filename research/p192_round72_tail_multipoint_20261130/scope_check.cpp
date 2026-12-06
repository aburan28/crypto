// Supplementary native scope/counter/journal checker. No field/group arithmetic.
// This file does not modify or replace the frozen evaluator or its raw counters.
#include <nlohmann/json.hpp>
#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using J = nlohmann::json;
using U = std::uint64_t;
namespace fs = std::filesystem;

namespace scope_check {
const std::string P192_P = "6277101735386680763835789423207666416083908700390324961279";
const std::string P192_R = "6277101735386680763835789423176059013767194773182842284081";
const std::map<unsigned, unsigned> orders{{11, 7}, {17, 19}, {211, 199}};
const std::map<unsigned, std::array<unsigned, 2>> widths{{11, {1, 3}}, {17, {2, 8}}, {211, {7, 35}}};
const std::array<std::string, 3> target_names{"public_Q", "mu_G", "relation_lambda_G"};
const std::array<unsigned, 8> historical_indices{0, 1, 4, 8, 9, 13, 17, 26};
const std::array<unsigned, 9> synthetic_indices{2, 3, 4, 5, 8, 13, 17, 22, 26};
const std::array<unsigned, 6> prefix_indices{2, 26, 27, 28, 31, 35};

void need(bool value, const std::string& message) {
    if (!value) throw std::runtime_error(message);
}

U integer(const J& value) {
    need(value.is_number_unsigned(), "unsigned integer required");
    return value.get<U>();
}

unsigned small_integer(const J& value) {
    U n = integer(value);
    need(n <= std::numeric_limits<unsigned>::max(), "small integer overflow");
    return static_cast<unsigned>(n);
}

void add(J& value, U increment = 1) {
    U previous = value.is_null() ? 0 : integer(value);
    need(increment <= std::numeric_limits<U>::max() - previous, "counter overflow");
    value = previous + increment;
}

void reject_floats(const J& value) {
    need(!value.is_number_float(), "floating numeric input is not permitted");
    if (value.is_structured()) for (const auto& child : value) reject_floats(child);
}

std::string read_bytes(const fs::path& path) {
    std::ifstream file(path, std::ios::binary);
    need(bool(file), "cannot open " + path.string());
    file.seekg(0, std::ios::end);
    auto size = file.tellg();
    need(size >= 0 && size <= std::streamoff(128 * 1024 * 1024), "input size limit");
    file.seekg(0, std::ios::beg);
    std::string bytes((std::istreambuf_iterator<char>(file)), {});
    need(!file.bad(), "input read failed");
    return bytes;
}

J parse(const std::string& bytes) {
    J result = J::parse(bytes);
    reject_floats(result); // Reject oversized JSON integer tokens converted to doubles.
    return result;
}

std::string digest(const std::string& bytes) {
    unsigned char output[EVP_MAX_MD_SIZE];
    unsigned length = 0;
    need(EVP_Digest(bytes.data(), bytes.size(), output, &length, EVP_sha256(), nullptr) == 1,
         "SHA256 failed");
    std::ostringstream stream;
    for (unsigned i = 0; i < length; ++i)
        stream << std::hex << std::setfill('0') << std::setw(2) << unsigned(output[i]);
    return stream.str();
}

void write_new(const fs::path& path, const J& value) {
    need(!fs::exists(path), "refusing to overwrite output: " + path.string());
    std::ofstream file(path, std::ios::binary);
    need(bool(file), "output open failed");
    file << value.dump(2) << '\n';
    need(bool(file), "output write failed");
}

std::string decimal(const J& value) {
    need(value.is_string(), "large/exact integer must be a decimal string");
    std::string text = value.get<std::string>();
    need(!text.empty() && (text.size() == 1 || text.front() != '0'), "noncanonical decimal");
    for (unsigned char c : text) need(c >= '0' && c <= '9', "invalid nonnegative decimal");
    return text;
}

void residue(const J& value, const std::string& modulus) {
    std::string text = decimal(value);
    need(text.size() < modulus.size() || (text.size() == modulus.size() && text < modulus),
         "residue outside modulus");
}

void point_encoding(const J& point, const std::string& modulus) {
    if (point.is_null()) return;
    need(point.is_array() && point.size() == 2, "point encoding");
    for (const auto& coordinate : point) {
        need(coordinate.is_array() && coordinate.size() <= 2, "Fp2 coordinate encoding");
        for (const auto& coefficient : coordinate) residue(coefficient, modulus);
        if (!coordinate.empty()) need(coordinate.back() != "0", "untrimmed coordinate");
    }
}

void costs(const J& value) {
    need(value.is_object(), "cost ledger must be an object");
    for (const auto& [stage, counters] : value.items()) {
        need(!stage.empty() && counters.is_object(), "cost stage encoding");
        for (const auto& [operation, count] : counters.items()) {
            need(!operation.empty(), "empty operation name");
            (void)integer(count);
        }
    }
}

void accumulate_costs(J& totals, const J& recorded) {
    costs(recorded);
    for (const auto& [stage, counters] : recorded.items()) {
        (void)stage;
        for (const auto& [operation, count] : counters.items()) add(totals[operation], integer(count));
    }
}

void no_cm(const J& row) {
    need(!row.contains("cm_complete_transport") && !row.contains("cm_target_only"),
         "unexpected CM object outside a standard F211 row");
}

unsigned layout_width(unsigned p, const std::string& layout) {
    need(layout == "sqrt" || layout == "cubic", "unknown layout");
    return widths.at(p)[layout == "cubic" ? 1 : 0];
}

void result_shape(const J& result, unsigned arm, unsigned coverage, unsigned width,
                  const std::string& order) {
    need(small_integer(result.at("arm")) == arm, "result arm mismatch");
    const auto& layout = result.at("layout");
    need(small_integer(layout.at("coverage")) == coverage &&
             small_integer(layout.at("width")) == width, "result coverage/width mismatch");
    std::string status = result.at("status").get<std::string>();
    need(status == "trivial" || status == "recovered" || status == "no_hit" ||
             status == "zero_denominator", "unknown result status");
    costs(result.at("costs"));
    std::string hash = result.at("surface_sha256").get<std::string>();
    need(hash.size() == 64, "surface hash length");
    for (char c : hash) need((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'), "surface hash encoding");
    const auto& witnesses = result.at("witnesses");
    const auto& zeros = result.at("zero_baby_chunks");
    need(witnesses.is_array() && zeros.is_array(), "result arrays");
    need(witnesses.size() <= 1, "multiple witnesses within the fixed subgroup prefix");
    if (status == "no_hit" || status == "zero_denominator")
        need(result.at("scalar").is_null(), "unexpected output scalar");
    else residue(result.at("scalar"), order);
    if (status == "trivial") {
        need(result.at("scalar") == "0" || result.at("scalar") == "1", "trivial scalar");
        need(witnesses.empty() && zeros.empty() && layout.size() == 2, "trivial result layout");
        return;
    }
    unsigned m = 2 * width + 1, full = coverage / m;
    unsigned blocks = arm & 1 ? (coverage + m - 1) / m : full;
    unsigned chunk = 1;
    while (chunk * chunk < width) ++chunk;
    need(small_integer(layout.at("full_blocks")) == full &&
             small_integer(layout.at("paired_blocks")) == blocks &&
             small_integer(layout.at("chunk_size")) == chunk &&
             small_integer(layout.at("tail_indices")) == (arm & 1 ? 0 : coverage - full * m),
         "derived block layout mismatch");
    unsigned dense_bound = 2 * (2 * chunk + 1) * (2 * chunk + 1);
    need(small_integer(layout.at("stored_point_slots")) == 2 * width + 2 * blocks + 7 &&
             small_integer(layout.at("dense_product_slot_bound")) == dense_bound &&
             small_integer(layout.at("max_individual_degree")) <= 2 * chunk &&
             small_integer(layout.at("max_product_coefficient_slots")) <= dense_bound,
         "layout storage/degree bounds");
    if (status == "no_hit") need(witnesses.empty(), "no-hit result has a witness");
    else need(witnesses.size() == 1, "nontrivial hit requires one witness");
    for (const auto& witness : witnesses) {
        need(small_integer(witness.at("j")) < coverage, "out-of-prefix witness");
        residue(witness.at("numerator"), order);
        residue(witness.at("denominator"), order);
        need(witness.at("status") == status, "witness/output status mismatch");
        if (status == "zero_denominator") need(witness.at("denominator") == "0", "denominator control");
        else {
            need(witness.at("denominator") != "0", "recovered zero denominator");
            residue(witness.at("scalar"), order);
            need(witness.at("scalar") == result.at("scalar"), "witness/output scalar mismatch");
        }
    }
    std::set<std::pair<unsigned, unsigned>> seen_zeros;
    for (const auto& zero : zeros) {
        unsigned baby = small_integer(zero.at("baby"));
        unsigned start = small_integer(zero.at("first_block"));
        unsigned end = small_integer(zero.at("block_end"));
        need(baby >= 1 && baby <= width && start < blocks && start % chunk == 0 &&
                 end == std::min(start + chunk, blocks), "zero baby/chunk bounds");
        need(seen_zeros.emplace(start, baby).second, "duplicate zero baby/chunk");
    }
}

void reference_shape(const J& row, unsigned coverage) {
    const auto& indices = row.at("reference_indices");
    need(indices.is_array() && indices.size() <= 1, "reference index shape");
    for (const auto& index : indices) need(small_integer(index) < coverage, "reference outside prefix");
    if (row.at("result").at("status") != "trivial") {
        J witness_indices = J::array();
        for (const auto& witness : row.at("result").at("witnesses")) witness_indices.push_back(witness.at("j"));
        need(witness_indices == indices, "saved reference/witness mismatch");
    }
}

struct Summary {
    J arms = J::object();
    U same_witnesses = 0, same_costs = 0;
    void include(const std::string& name, const J& result) {
        auto& entry = arms[name];
        if (entry.is_null()) entry = {{"queries", U(0)}, {"statuses", J::object()}, {"operation_totals", J::object()}};
        add(entry["queries"]);
        add(entry["statuses"][result.at("status").get<std::string>()]);
        accumulate_costs(entry["operation_totals"], result.at("costs"));
    }
    J json() const {
        return {{"arms", arms}, {"cm_complete_same_witness_sets", same_witnesses},
                {"cm_complete_same_cost_ledgers", same_costs}};
    }
};

void header(const J& document, const std::string& mode, unsigned arm) {
    need(document.at("schema") == "round72-tail-multipoint/v1" && document.at("mode") == mode,
         "result schema/mode");
    need(small_integer(document.at("arm")) == arm && arm < 4, "document arm");
    need(document.at("tail") == (arm & 1 ? "paired-clipped" : "explicit") &&
             document.at("backend") == (arm & 2 ? "flint-row-precomp" : "direct"), "arm metadata");
    need(document.at("rows").is_array() && document.at("prefix_controls").is_array(), "scope arrays");
}

struct Journal {
    std::ifstream file;
    U records = 0;
    explicit Journal(const fs::path& path) : file(path) { need(bool(file), "journal open: " + path.string()); }
    void expect(const std::string& kind, const J& row) {
        std::string line;
        need(bool(std::getline(file, line)), "journal ended before complete scope");
        need(!line.empty() && line.size() <= 8 * 1024 * 1024, "journal line size");
        J saved = parse(line);
        need(saved.is_object() && saved.size() == 2 && saved.at("kind") == kind && saved.at("row") == row,
             "journal record mismatch at " + std::to_string(records));
        ++records;
    }
    void finish() {
        std::string line;
        need(!std::getline(file, line) && !file.bad(), "extra or unreadable journal records");
    }
};

U check_journal(const fs::path& path, const J& document, bool small) {
    Journal journal(path);
    std::size_t control_index = 0;
    for (const auto& row : document.at("rows")) {
        if (small && small_integer(row.at("k_fixture_only")) > 1) {
            for (unsigned s : {0u, 2u}) {
                need(control_index < document.at("controls").size(), "journal control association");
                const auto& control = document.at("controls")[control_index++];
                need(control.at("p") == row.at("p") && control.at("k_fixture_only") == row.at("k_fixture_only") &&
                         control.at("layout_name") == row.at("layout_name") && small_integer(control.at("s")) == s,
                     "journal control/row order");
                journal.expect("control", control);
            }
        }
        journal.expect("row", row);
    }
    if (small) need(control_index == document.at("controls").size(), "unconsumed journal controls");
    for (const auto& row : document.at("prefix_controls")) journal.expect("prefix", row);
    journal.finish();
    return journal.records;
}

J check_small(const J& document, unsigned arm, const fs::path& journal_path) {
    header(document, "small", arm);
    need(document.at("rows").size() == 450, "small standard row count");
    need(document.at("controls").is_array() && document.at("controls").size() == 876, "small U-control count");
    need(document.at("prefix_controls").size() == 796, "F211 prefix scope count");
    need(document.at("cm").at("zeta") == "14" && document.at("cm").at("lambda") == "106", "fixed CM calibration");
    costs(document.at("cm").at("setup_costs"));
    using Key = std::tuple<unsigned, unsigned, std::string>;
    std::set<Key> standard;
    std::set<std::tuple<unsigned, unsigned, std::string, unsigned>> controls_seen, prefixes;
    Summary summary;
    U complete = 0, target_only = 0, derived_non_infinite = 0, derived_infinite = 0;
    J complete_transport = J::object();
    for (const auto& row : document.at("rows")) {
        unsigned p = small_integer(row.at("p")), k = small_integer(row.at("k_fixture_only"));
        std::string layout = row.at("layout_name").get<std::string>();
        need(orders.count(p) && k < orders.at(p), "standard fixture membership");
        need(standard.emplace(p, k, layout).second, "duplicate standard fixture");
        unsigned order = orders.at(p), width = layout_width(p, layout);
        const auto& result = row.at("result");
        result_shape(result, arm, order, width, std::to_string(order));
        reference_shape(row, order);
        need(result.at("scalar") == std::to_string(k), "standard fixture scalar");
        need(result.at("status") == (k < 2 ? "trivial" : "recovered"), "standard fixture status");
        need(row.at("changed_scalar_rejected") == true && row.at("rational_shift_rejected") == true, "missing standard negative controls");
        if (k > 1) need(row.at("wrong_j_sign_rejected") == true, "missing sign control");
        std::string name = "F" + std::to_string(p) + "_" + layout;
        summary.include(name, result);
        if (p != 211) { no_cm(row); continue; }
        need(row.contains("cm_complete_transport") && row.contains("cm_target_only"), "missing mandatory F211 CM object");
        ++complete;
        ++target_only;
        const auto& full = row.at("cm_complete_transport");
        const auto& partial = row.at("cm_target_only");
        result_shape(full.at("result"), arm, order, width, std::to_string(order));
        result_shape(partial.at("result"), arm, order, width, std::to_string(order));
        reference_shape(full, order);
        reference_shape(partial, order);
        need(full.at("reference_indices") == row.at("reference_indices") &&
                 full.at("result").at("scalar") == result.at("scalar") &&
                 full.at("result").at("witnesses") == result.at("witnesses"), "complete CM saved transport mismatch");
        ++summary.same_witnesses;
        if (full.at("result").at("costs") == result.at("costs")) ++summary.same_costs;
        need(partial.at("same_scalar_rejected") == (k != 0), "target-only CM control flag");
        need(!partial.at("result").at("scalar").is_null(), "target-only CM missing scalar");
        if (k != 0) {
            need(partial.at("result").at("scalar") != result.at("scalar"), "target-only CM scalar falsely unchanged");
            ++derived_non_infinite;
        } else {
            need(partial.at("result").at("scalar") == "0", "infinite target-only fixture scalar");
            ++derived_infinite;
        }
        accumulate_costs(complete_transport, full.at("transport_costs"));
        summary.include(name + "_cm_complete", full.at("result"));
        summary.include(name + "_cm_target_only", partial.at("result"));
    }
    need(standard.size() == 450 && complete == 398 && target_only == 398, "complete standard/CM scope");
    for (const auto& row : document.at("controls")) {
        no_cm(row);
        unsigned p = small_integer(row.at("p")), k = small_integer(row.at("k_fixture_only")), s = small_integer(row.at("s"));
        std::string layout = row.at("layout_name").get<std::string>();
        need(orders.count(p) && k > 1 && k < orders.at(p) && (s == 0 || s == 2) && standard.count({p, k, layout}), "U-control membership");
        need(controls_seen.emplace(p, k, layout, s).second, "duplicate U control");
        const auto& result = row.at("result");
        result_shape(result, arm, orders.at(p), layout_width(p, layout), std::to_string(orders.at(p)));
        reference_shape(row, orders.at(p));
        need(row.at("reference_indices") == J::array({s}) && result.at("status") == "zero_denominator", "U-control witness/status");
        need(result.at("witnesses")[0].at("numerator") == "0", "U-control numerator");
        summary.include("zero_denominator_controls", result);
    }
    for (const auto& row : document.at("prefix_controls")) {
        no_cm(row);
        unsigned p = small_integer(row.at("p")), k = small_integer(row.at("k_fixture_only"));
        unsigned coverage = small_integer(row.at("coverage"));
        std::string layout = row.at("layout_name").get<std::string>();
        need(p == 211 && k < 199 && (coverage == 1 || coverage == 198), "F211 prefix membership");
        need(prefixes.emplace(p, k, layout, coverage).second, "duplicate F211 prefix fixture");
        const auto& result = row.at("result");
        result_shape(result, arm, coverage, layout_width(p, layout), "199");
        reference_shape(row, coverage);
        if (k < 2) need(result.at("status") == "trivial" && result.at("scalar") == std::to_string(k), "trivial prefix fixture");
        else if (row.at("reference_indices").empty()) need(result.at("status") == "no_hit", "empty prefix status");
        else need(result.at("status") == "recovered" && result.at("scalar") == std::to_string(k), "prefix recovered fixture");
        summary.include("prefix_controls", result);
    }
    need(controls_seen.size() == 876 && prefixes.size() == 796, "complete control/prefix scope");
    need(summary.json() == document.at("summary"), "small summary differs from recomputed counters/statuses");
    U journal_records = check_journal(journal_path, document, true);
    need(journal_records == 2122, "small journal scope count");
    return {{"standard_rows", standard.size()}, {"zero_denominator_controls", controls_seen.size()},
            {"cm_complete_rows", complete}, {"cm_target_only_rows", target_only}, {"prefix_rows", prefixes.size()},
            {"journal_records", journal_records}, {"recomputed_summary", summary.json()},
            {"cm_setup_recorded", document.at("cm")},
            {"cm_complete_transport_recorded_operation_totals", complete_transport},
            {"target_only_transport_source_derived", {
                {"classification", "source-derived; not measured counters"},
                {"source", "extractor.cpp:284,290: psi(Q) multiplies x once unless Q is infinity"},
                {"fixture_basis", "complete unique F211 standard fixtures; only k=0 is infinity"},
                {"non_infinite_calls", derived_non_infinite}, {"infinite_calls", derived_infinite},
                {"extension_mul_outside_group", derived_non_infinite}, {"saved_counters_changed", false}}}};
}

J check_p192(const J& document, unsigned arm, const fs::path& journal_path) {
    header(document, "p192", arm);
    need(document.at("p") == P192_P && document.at("r") == P192_R, "fixed P192 exact integer strings");
    need(!document.contains("controls") && !document.contains("cm"), "unexpected P192 controls/CM section");
    need(document.at("rows").size() == 36 && document.at("prefix_controls").size() == 18, "P192 scope counts");
    point_encoding(document.at("setup").at("G"), P192_P);
    point_encoding(document.at("setup").at("P"), P192_P);
    need(!document.at("setup").at("G").is_null(), "missing P192 generator");
    std::map<std::string, unsigned> historical, synthetic;
    std::set<std::string> actual(target_names.begin(), target_names.end()), names;
    for (const auto& target : target_names) for (unsigned j : historical_indices)
        historical.emplace("round63_" + target + "_" + std::to_string(j), j);
    for (unsigned s : synthetic_indices) synthetic.emplace("synthetic_s" + std::to_string(s), s);
    Summary summary;
    U zero_count = 0, synthetic_count = 0, actual_count = 0;
    for (const auto& row : document.at("rows")) {
        no_cm(row);
        std::string name = row.at("name").get<std::string>();
        need(names.insert(name).second, "duplicate P192 name");
        point_encoding(row.at("Q"), P192_P);
        point_encoding(row.at("U"), P192_P);
        const auto& result = row.at("result");
        result_shape(result, arm, 27, 4, P192_R);
        reference_shape(row, 27);
        if (historical.count(name)) {
            unsigned j = historical.at(name);
            need(row.at("alpha") == std::to_string(j) && row.at("beta") == (j ? "-" + std::to_string(j) : "0"), "historical P192 labels");
            need(row.at("reference_indices") == J::array({j}) && result.at("status") == "zero_denominator" &&
                     row.at("changed_witness_rejected") == true, "historical P192 control");
            need(result.at("witnesses")[0].at("numerator") == "0", "historical zero numerator");
            ++zero_count;
        } else {
            need(row.at("alpha") == "1" && row.at("beta") == "0" && row.at("U") == document.at("setup").at("G"), "standard P192 public labels");
            if (synthetic.count(name)) {
                unsigned s = synthetic.at(name);
                residue(row.at("fixture_scalar_outside_solver"), P192_R);
                need(row.at("reference_indices") == J::array({s}) && result.at("status") == "recovered" &&
                         result.at("scalar") == row.at("fixture_scalar_outside_solver"), "P192 synthetic saved fixture");
                ++synthetic_count;
            } else {
                need(actual.count(name) && result.at("status") == "no_hit" && row.at("reference_indices").empty(), "actual P192 fixed-prefix result");
                ++actual_count;
            }
        }
        summary.include("p192_prefix", result);
    }
    need(names.size() == 36 && zero_count == 24 && synthetic_count == 9 && actual_count == 3, "complete original P192 scope");
    std::set<std::pair<unsigned, unsigned>> prefixes;
    std::set<unsigned> allowed_s(prefix_indices.begin(), prefix_indices.end());
    for (const auto& row : document.at("prefix_controls")) {
        no_cm(row);
        unsigned coverage = small_integer(row.at("coverage")), s = small_integer(row.at("s_fixture_only"));
        need(row.at("p") == P192_P && (coverage == 1 || coverage == 26 || coverage == 28) && allowed_s.count(s), "P192 prefix fixture membership");
        need(prefixes.emplace(coverage, s).second, "duplicate P192 prefix fixture");
        residue(row.at("fixture_scalar_outside_solver"), P192_R);
        const auto& result = row.at("result");
        result_shape(result, arm, coverage, 4, P192_R);
        reference_shape(row, coverage);
        if (s < coverage)
            need(row.at("reference_indices") == J::array({s}) && result.at("status") == "recovered" && result.at("scalar") == row.at("fixture_scalar_outside_solver"), "clipped P192 recovery");
        else need(row.at("reference_indices").empty() && result.at("status") == "no_hit", "clipped P192 exclusion");
        summary.include("prefix_controls", result);
    }
    need(prefixes.size() == 18, "complete P192 prefix scope");
    need(summary.json() == document.at("summary"), "P192 summary differs from recomputed counters/statuses");
    U journal_records = check_journal(journal_path, document, false);
    need(journal_records == 54, "P192 journal scope count");
    return {{"original_rows", names.size()}, {"historical_zero_denominator_rows", zero_count},
            {"synthetic_recovered_rows", synthetic_count}, {"actual_prefix_no_hit_rows", actual_count},
            {"prefix_rows", prefixes.size()}, {"journal_records", journal_records}, {"recomputed_summary", summary.json()}};
}

J check(const fs::path& directory) {
    J output = {{"schema", "round72-supplementary-scope/v1"}, {"arms", J::array()}, {"files", J::object()}};
    U records = 0, source_derived = 0;
    for (unsigned arm = 0; arm < 4; ++arm) {
        J row = {{"arm", arm}};
        for (const std::string& mode : {std::string("small"), std::string("p192")}) {
            fs::path path = directory / (mode + "-" + std::to_string(arm) + ".json");
            std::string bytes = read_bytes(path);
            J document = parse(bytes);
            fs::path journal_path = path.string() + ".progress.jsonl";
            row[mode] = mode == "small" ? check_small(document, arm, journal_path) : check_p192(document, arm, journal_path);
            records += integer(row[mode].at("journal_records"));
            output["files"][path.string()] = {{"sha256", digest(bytes)}, {"bytes", bytes.size()}};
            std::string journal_bytes = read_bytes(journal_path);
            output["files"][journal_path.string()] = {{"sha256", digest(journal_bytes)}, {"bytes", journal_bytes.size()}};
        }
        source_derived += integer(row["small"]["target_only_transport_source_derived"]["extension_mul_outside_group"]);
        output["arms"].push_back(row);
    }
    need(records == 8704 && source_derived == 1584, "complete four-arm supplementary totals");
    output["journal_records_checked"] = records;
    output["target_only_transport_source_derived_total"] = {
        {"classification", "source-derived; not measured counters"},
        {"extension_mul_outside_group", source_derived}, {"saved_counters_changed", false}};
    output["scope"] = "Complete fixed fixture membership, mandatory CM objects, result layout/record consistency, independently recomputed summaries and exact ordered journals. No field/group arithmetic is executed; this is not independent arithmetic verification. Frozen evaluator/direct-reference arithmetic is shared. Whole-result diagnostic replay remains required.";
    output["all_checks_pass"] = true;
    return output;
}

J mutate(const std::string& mode, const fs::path& input) {
    J document = parse(read_bytes(input));
    unsigned arm = small_integer(document.at("arm"));
    std::string saved_mode = document.at("mode").get<std::string>();
    need(saved_mode == "small" || saved_mode == "p192", "mutation input mode");
    header(document, saved_mode, arm);
    if (mode == "--mutate-prefix") {
        need(!document.at("prefix_controls").empty(), "no prefix controls to mutate");
        document["prefix_controls"].clear();
    } else if (mode == "--mutate-cm") {
        need(saved_mode == "small", "CM mutation requires small result");
        bool changed = false;
        for (auto& row : document["rows"]) if (small_integer(row.at("p")) == 211) {
            need(row.erase("cm_complete_transport") == 1, "CM object already absent");
            changed = true;
            break;
        }
        need(changed, "no F211 row to mutate");
    } else if (mode == "--mutate-summary") {
        auto& arms = document.at("summary").at("arms");
        need(arms.is_object() && !arms.empty(), "no summary arm to mutate");
        add(arms.begin().value().at("queries"));
    } else throw std::runtime_error("unknown mutation mode");
    return document;
}
} // namespace scope_check

int main(int argc, char** argv) {
    try {
        scope_check::need(argc == 4, "usage: scope_check --check RUN_DIR OUT | --mutate-prefix|--mutate-cm|--mutate-summary INPUT OUT");
        std::string mode = argv[1];
        J output = mode == "--check" ? scope_check::check(argv[2]) : scope_check::mutate(mode, argv[2]);
        scope_check::write_new(argv[3], output);
        std::cout << (mode == "--check" ? "supplementary scope/counter/journal checks passed" : "negative-control copy written") << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

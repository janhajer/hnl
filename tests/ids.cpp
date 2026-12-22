// The code names particles by the pdg enum of id.hh, not by their numbers

#include <cctype>
#include <filesystem>
#include <fstream>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "Pythia8/Pythia.h"

#include "pythia.hh"

namespace {

std::string read(std::filesystem::path const& path) {
    std::ifstream file(path);
    std::stringstream content;
    content << file.rdbuf();
    return content.str();
}

// the integers of a line of code outside of strings and // comments, without those that are part of a name or of another number
std::vector<std::string> integers(std::string const& line) {
    std::vector<std::string> result;
    auto in_word = [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '.' || c == '\''; };
    for (std::size_t pos = 0; pos < line.size();) {
        if (line.compare(pos, 2, "//") == 0) break;
        if (line[pos] == '"') {
            for (++pos; pos < line.size() && line[pos] != '"'; ++pos) if (line[pos] == '\\') ++pos;
            ++pos;
        } else if (in_word(line[pos])) {
            auto begin = pos;
            while (pos < line.size() && in_word(line[pos])) ++pos;
            auto word = line.substr(begin, pos - begin);
            if (word.find_first_not_of("0123456789") == std::string::npos) result.push_back(word);
        } else ++pos;
    }
    return result;
}

// the names of the pdg enum by number; those below 100 (quarks, leptons, photon, W) are too often ordinary numbers to look for
std::map<std::string, std::string> names(std::string const& header) {
    auto begin = header.find("enum : int {"), end = header.find("};", begin);
    REQUIRE(begin != std::string::npos);
    REQUIRE(end != std::string::npos);
    auto body = std::regex_replace(header.substr(begin, end - begin), std::regex("//[^\n]*"), "");
    std::regex const entry("(\\w+) = (\\d{3,})");
    std::map<std::string, std::string> result;
    for (std::sregex_iterator match(body.begin(), body.end(), entry), last; match != last; ++match) result[(*match)[2]] = (*match)[1];
    return result;
}

}

TEST_CASE("integers in a line of code", "[ids]") {
    using List = std::vector<std::string>;
    CHECK(integers("case 211 : x = {-321, 1.211, 211., 1e211, a_211}; // 111") == List{"211", "321"});
    CHECK(integers("readString(\"211:m0 = \\\"1\\\" 113\") == 213") == List{"213"});
}

TEST_CASE("particles are named by the pdg enum, not by their numbers", "[ids]") {
    std::filesystem::path const root = SOURCE_DIR;
    auto const known = names(read(root / "src" / "id.hh"));
    REQUIRE(known.size() > 50);
    REQUIRE(known.at("211") == "pi_plus");
    Pythia8::Pythia pythia(hnl::xml_dir(), false);
    auto& data = pythia.particleData;
    // the hadrons and diquarks of Pythia that are not in the enum
    auto missing = [&](std::string const& integer) {
        if (integer.size() < 3 || integer.size() > 9) return false;
        int id = std::stoi(integer);
        return data.isParticle(id) && (data.isHadron(id) || data.isDiquark(id));
    };
    int files = 0;
    for (auto folder : {"src", "apps", "tests"}) for (auto const& item : std::filesystem::recursive_directory_iterator(root / folder)) {
        auto const& path = item.path();
        if ((path.extension() != ".cpp" && path.extension() != ".hh") || path.filename() == "id.hh") continue;
        ++files;
        std::istringstream lines(read(path));
        std::string line;
        for (int number = 1; std::getline(lines, line); ++number) for (auto const& integer : integers(line)) {
            auto name = known.find(integer);
            if (name != known.end()) FAIL_CHECK(path.string() << ":" << number << ": use pdg::" << name->second << " instead of " << integer);
            else if (missing(integer)) FAIL_CHECK(path.string() << ":" << number << ": " << integer << " is " << data.name(std::stoi(integer)) << ", add it to the pdg enum");
        }
    }
    CHECK(files > 20);
}

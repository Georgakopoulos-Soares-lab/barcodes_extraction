// Minimal JSON reader for the scheduler file format only.
//
// The scheduler is a flat object mapping bucket id -> array of inputs, where an
// input is either a path string or an object with a "path" field:
//
//   {"0": ["/a.fna.gz", {"path": "/b.fastq.gz", "cat": "metagenome"}], "1": [...]}
//
// That is the entire grammar we need, so this parses it directly rather than
// pulling in a full JSON library as a build dependency.
#pragma once
#include <string>
#include <vector>
#include <map>
#include <stdexcept>
#include <cctype>

namespace bdb {

class SchedulerJson {
public:
    // bucket id (as written in the file) -> input paths
    std::map<std::string, std::vector<std::string>> buckets;

    static SchedulerJson parse(const std::string& text) {
        SchedulerJson out;
        size_t i = 0;
        skip_ws(text, i);
        expect(text, i, '{');
        skip_ws(text, i);
        if (peek(text, i) == '}') { ++i; return out; }
        for (;;) {
            skip_ws(text, i);
            const std::string key = parse_string(text, i);
            skip_ws(text, i);
            expect(text, i, ':');
            skip_ws(text, i);
            out.buckets[key] = parse_array(text, i, key);
            skip_ws(text, i);
            const char c = peek(text, i);
            if (c == ',') { ++i; continue; }
            if (c == '}') { ++i; break; }
            fail("expected ',' or '}' after bucket \"" + key + "\"");
        }
        return out;
    }

private:
    [[noreturn]] static void fail(const std::string& msg) {
        throw std::runtime_error("scheduler json: " + msg);
    }
    static char peek(const std::string& s, size_t i) {
        if (i >= s.size()) fail("unexpected end of input");
        return s[i];
    }
    static void skip_ws(const std::string& s, size_t& i) {
        while (i < s.size() && std::isspace((unsigned char)s[i])) ++i;
    }
    static void expect(const std::string& s, size_t& i, char c) {
        if (peek(s, i) != c) fail(std::string("expected '") + c + "' at offset " + std::to_string(i));
        ++i;
    }

    static std::string parse_string(const std::string& s, size_t& i) {
        expect(s, i, '"');
        std::string out;
        while (i < s.size() && s[i] != '"') {
            if (s[i] == '\\' && i + 1 < s.size()) {
                ++i;
                switch (s[i]) {
                    case 'n': out.push_back('\n'); break;
                    case 't': out.push_back('\t'); break;
                    case 'r': out.push_back('\r'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case '/': out.push_back('/');  break;
                    case '"': out.push_back('"');  break;
                    case '\\': out.push_back('\\'); break;
                    default: out.push_back(s[i]); break;
                }
                ++i;
            } else {
                out.push_back(s[i++]);
            }
        }
        expect(s, i, '"');
        return out;
    }

    // Consume one JSON value, returning it only if it is a path we care about.
    static bool parse_input(const std::string& s, size_t& i, const std::string& key, std::string& path) {
        skip_ws(s, i);
        const char c = peek(s, i);
        if (c == '"') { path = parse_string(s, i); return true; }
        if (c != '{') fail("bucket \"" + key + "\": element is neither a string nor an object");
        // object form: keep the "path" field, skip everything else
        ++i;
        bool found = false;
        skip_ws(s, i);
        if (peek(s, i) == '}') { ++i; fail("bucket \"" + key + "\": object element has no \"path\""); }
        for (;;) {
            skip_ws(s, i);
            const std::string field = parse_string(s, i);
            skip_ws(s, i);
            expect(s, i, ':');
            skip_ws(s, i);
            if (field == "path") { path = parse_string(s, i); found = true; }
            else                 { skip_value(s, i); }
            skip_ws(s, i);
            const char d = peek(s, i);
            if (d == ',') { ++i; continue; }
            if (d == '}') { ++i; break; }
            fail("bucket \"" + key + "\": malformed object element");
        }
        if (!found) fail("bucket \"" + key + "\": object element has no \"path\" field");
        return true;
    }

    static void skip_value(const std::string& s, size_t& i) {
        skip_ws(s, i);
        const char c = peek(s, i);
        if (c == '"') { parse_string(s, i); return; }
        if (c == '{' || c == '[') {
            const char open = c, close = (c == '{') ? '}' : ']';
            int depth = 0;
            for (; i < s.size(); ++i) {
                if (s[i] == '"') { parse_string(s, i); --i; continue; }
                if (s[i] == open) ++depth;
                else if (s[i] == close) { if (--depth == 0) { ++i; return; } }
            }
            fail("unterminated value");
        }
        while (i < s.size() && s[i] != ',' && s[i] != '}' && s[i] != ']') ++i;
    }

    static std::vector<std::string> parse_array(const std::string& s, size_t& i, const std::string& key) {
        expect(s, i, '[');
        std::vector<std::string> out;
        skip_ws(s, i);
        if (peek(s, i) == ']') { ++i; return out; }
        for (;;) {
            std::string p;
            if (parse_input(s, i, key, p)) out.push_back(std::move(p));
            skip_ws(s, i);
            const char c = peek(s, i);
            if (c == ',') { ++i; continue; }
            if (c == ']') { ++i; break; }
            fail("bucket \"" + key + "\": expected ',' or ']'");
        }
        return out;
    }
};

}  // namespace bdb

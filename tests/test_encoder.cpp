#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

extern "C" {
#include "reed-solomon.h"
}

namespace {

int g_failures = 0;

void check(bool cond, const char* name, const std::string& detail = {}) {
    if (!cond) {
        std::cerr << "FAIL: " << name;
        if (!detail.empty()) std::cerr << " (" << detail << ")";
        std::cerr << "\n";
        ++g_failures;
    }
}

uint8_t gf_mul_ref(uint8_t a, uint8_t b, uint16_t prim) {
    uint8_t res = 0;
    for (int i = 0; i < 8; ++i) {
        if (b & 1u) res ^= a;
        bool hi = (a & 0x80u) != 0;
        a = static_cast<uint8_t>(a << 1);
        if (hi) a ^= static_cast<uint8_t>(prim & 0xFFu);
        b >>= 1;
    }
    return res;
}

std::vector<uint8_t> build_exp_ref(uint16_t prim) {
    std::vector<uint8_t> exp(512, 0);
    uint16_t x = 1;
    exp[0] = 1;
    for (int i = 1; i < 512; ++i) {
        x = static_cast<uint16_t>(x << 1);
        if (x > 255) x ^= prim;
        exp[i] = static_cast<uint8_t>(x);
    }
    return exp;
}

// High-to-low monic generator polynomial g[0]*x^r + g[1]*x^(r-1) + ... + g[r]
std::vector<uint8_t> build_generator_ref(uint16_t prim, uint8_t fcr, uint8_t gap, size_t nroots) {
    auto exp = build_exp_ref(prim);
    std::vector<uint8_t> g = {1};
    for (size_t i = 0; i < nroots; ++i) {
        uint8_t root = exp[(static_cast<size_t>(gap) * (static_cast<size_t>(fcr) + i)) % 255u];
        std::vector<uint8_t> next(g.size() + 1, 0);
        for (size_t j = 0; j < g.size(); ++j) {
            next[j] ^= g[j];
            next[j + 1] ^= gf_mul_ref(g[j], root, prim);
        }
        g = std::move(next);
    }
    return g;
}

std::vector<uint8_t> rs_encode_ref(const uint8_t* msg, size_t msg_len,
                                   uint16_t prim, uint8_t fcr, uint8_t gap, size_t nroots) {
    auto g = build_generator_ref(prim, fcr, gap, nroots);
    std::vector<uint8_t> rem(msg_len + nroots, 0);
    if (msg_len > 0) std::memcpy(rem.data(), msg, msg_len);
    for (size_t i = 0; i < msg_len; ++i) {
        uint8_t c = rem[i];
        if (c != 0) {
            for (size_t j = 1; j <= nroots; ++j) {
                rem[i + j] ^= gf_mul_ref(c, g[j], prim);
            }
        }
    }
    std::vector<uint8_t> out(msg_len + nroots, 0);
    if (msg_len > 0) std::memcpy(out.data(), msg, msg_len);
    std::memcpy(out.data() + msg_len, rem.data() + msg_len, nroots);
    return out;
}

uint32_t xorshift32(uint32_t& s) {
    uint32_t x = s;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    s = x;
    return x;
}

void test_rs_config(const char* label, uint16_t prim, uint8_t fcr, uint8_t gap, size_t nroots) {
    correct_reed_solomon* rs = correct_reed_solomon_create(prim, fcr, gap, nroots);
    check(rs != nullptr, label, "create failed");
    if (!rs) return;

    const size_t max_msg = 255 - nroots;
    std::vector<size_t> lengths = {0, 1, 2, 7, 17, 63, 100, max_msg - 1, max_msg};

    uint32_t rng = static_cast<uint32_t>(prim ^ (nroots << 8) ^ 0xA5A55A5Au);
    for (size_t len : lengths) {
        if (len > max_msg) continue;
        std::vector<uint8_t> msg(len);
        for (size_t i = 0; i < len; ++i) msg[i] = static_cast<uint8_t>(xorshift32(rng) & 0xFFu);

        auto expected = rs_encode_ref(msg.data(), len, prim, fcr, gap, nroots);

        // Out-of-place
        std::vector<uint8_t> out(len + nroots, 0xCC);
        ssize_t ret = correct_reed_solomon_encode(rs, msg.data(), len, out.data());
        check(ret == 255, label, "out-of-place return value");
        check(out == expected, label, "out-of-place mismatch at len=" + std::to_string(len));

        // In-place (msg == encoded)
        std::vector<uint8_t> in_place(len + nroots, 0x55);
        if (len > 0) std::memcpy(in_place.data(), msg.data(), len);
        ret = correct_reed_solomon_encode(rs, in_place.data(), len, in_place.data());
        check(ret == 255, label, "in-place return value");
        check(in_place == expected, label, "in-place mismatch at len=" + std::to_string(len));

        // Overlapping (encoded = msg + 1)
        if (len >= 2) {
            std::vector<uint8_t> overlap(len + nroots + 4, 0x77);
            std::memcpy(overlap.data(), msg.data(), len);
            ret = correct_reed_solomon_encode(rs, overlap.data(), len, overlap.data() + 1);
            check(ret == 255, label, "overlap return value");
            std::vector<uint8_t> got(overlap.begin() + 1, overlap.begin() + 1 + static_cast<ptrdiff_t>(len + nroots));
            check(got == expected, label, "overlap mismatch at len=" + std::to_string(len));
        }
    }

    // Error path: msg_length > message_length must return -1
    std::vector<uint8_t> too_long(max_msg + 1, 0x42);
    std::vector<uint8_t> dummy_out(256, 0);
    ssize_t err_ret = correct_reed_solomon_encode(rs, too_long.data(), max_msg + 1, dummy_out.data());
    check(err_ret == -1, label, "oversized message must return -1");

    correct_reed_solomon_destroy(rs);
}

// Minimal uncompressed 8-bit grayscale PNG writer (zlib stored blocks, zero extra deps)
uint32_t crc32_bytes(const uint8_t* data, size_t len) {
    uint32_t crc = 0xFFFFFFFFu;
    for (size_t i = 0; i < len; ++i) {
        crc ^= data[i];
        for (int b = 0; b < 8; ++b) {
            crc = (crc & 1u) ? ((crc >> 1) ^ 0xEDB88320u) : (crc >> 1);
        }
    }
    return ~crc;
}

void append_be32(std::vector<uint8_t>& out, uint32_t v) {
    out.push_back(static_cast<uint8_t>((v >> 24) & 0xFFu));
    out.push_back(static_cast<uint8_t>((v >> 16) & 0xFFu));
    out.push_back(static_cast<uint8_t>((v >> 8) & 0xFFu));
    out.push_back(static_cast<uint8_t>(v & 0xFFu));
}

void append_png_chunk(std::vector<uint8_t>& out, const char tag[4], const std::vector<uint8_t>& body) {
    append_be32(out, static_cast<uint32_t>(body.size()));
    size_t crc_start = out.size();
    for (int i = 0; i < 4; ++i) out.push_back(static_cast<uint8_t>(tag[i]));
    out.insert(out.end(), body.begin(), body.end());
    uint32_t crc = crc32_bytes(out.data() + crc_start, 4 + body.size());
    append_be32(out, crc);
}

bool write_test_png(const std::string& path, int w, int h, uint32_t seed) {
    std::vector<uint8_t> raw;
    raw.reserve(static_cast<size_t>(h) * (1 + static_cast<size_t>(w)));
    uint32_t rng = seed;
    for (int y = 0; y < h; ++y) {
        raw.push_back(0); // filter type None
        for (int x = 0; x < w; ++x) {
            uint8_t v = static_cast<uint8_t>((x * 7 + y * 13 + (xorshift32(rng) & 0x3Fu)) & 0xFFu);
            raw.push_back(v);
        }
    }

    // Zlib stored stream (header 0x78 0x01 + stored blocks <= 65535 + Adler-32)
    std::vector<uint8_t> z;
    z.push_back(0x78);
    z.push_back(0x01);
    size_t off = 0;
    while (off < raw.size()) {
        size_t chunk = raw.size() - off;
        if (chunk > 65535u) chunk = 65535u;
        bool last = (off + chunk == raw.size());
        z.push_back(last ? 0x01u : 0x00u);
        uint16_t len16 = static_cast<uint16_t>(chunk);
        uint16_t nlen16 = static_cast<uint16_t>(~len16);
        z.push_back(static_cast<uint8_t>(len16 & 0xFFu));
        z.push_back(static_cast<uint8_t>((len16 >> 8) & 0xFFu));
        z.push_back(static_cast<uint8_t>(nlen16 & 0xFFu));
        z.push_back(static_cast<uint8_t>((nlen16 >> 8) & 0xFFu));
        z.insert(z.end(), raw.begin() + static_cast<ptrdiff_t>(off),
                 raw.begin() + static_cast<ptrdiff_t>(off + chunk));
        off += chunk;
    }
    uint32_t s1 = 1, s2 = 0;
    for (uint8_t b : raw) {
        s1 = (s1 + b) % 65521u;
        s2 = (s2 + s1) % 65521u;
    }
    append_be32(z, (s2 << 16) | s1);

    std::vector<uint8_t> png = {0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A};
    std::vector<uint8_t> ihdr;
    append_be32(ihdr, static_cast<uint32_t>(w));
    append_be32(ihdr, static_cast<uint32_t>(h));
    ihdr.push_back(8); ihdr.push_back(0); ihdr.push_back(0); ihdr.push_back(0); ihdr.push_back(0);
    append_png_chunk(png, "IHDR", ihdr);
    append_png_chunk(png, "IDAT", z);
    append_png_chunk(png, "IEND", {});

    std::ofstream f(path, std::ios::binary);
    f.write(reinterpret_cast<const char*>(png.data()), static_cast<std::streamsize>(png.size()));
    return f.good();
}

std::vector<uint8_t> read_file_bytes(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return {};
    return std::vector<uint8_t>(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

// Independent CCSDS PRBS + bit-serial NRZ-M transform over a full CADU stream
std::vector<uint8_t> cadu_to_tx_ref(const std::vector<uint8_t>& cadu) {
    static constexpr uint8_t CCSDS_PN[255] = {
        0xff, 0x48, 0x0e, 0xc0, 0x9a, 0x0d, 0x70, 0xbc, 0x8e, 0x2c, 0x93, 0xad, 0xa7, 0xb7, 0x46, 0xce,
        0x5a, 0x97, 0x7d, 0xcc, 0x32, 0xa2, 0xbf, 0x3e, 0x0a, 0x10, 0xf1, 0x88, 0x94, 0xcd, 0xea, 0xb1,
        0xfe, 0x90, 0x1d, 0x81, 0x34, 0x1a, 0xe1, 0x79, 0x1c, 0x59, 0x27, 0x5b, 0x4f, 0x6e, 0x8d, 0x9c,
        0xb5, 0x2e, 0xfb, 0x98, 0x65, 0x45, 0x7e, 0x7c, 0x14, 0x21, 0xe3, 0x11, 0x29, 0x9b, 0xd5, 0x63,
        0xfd, 0x20, 0x3b, 0x02, 0x68, 0x35, 0xc2, 0xf2, 0x38, 0xb2, 0x4e, 0xb6, 0x9e, 0xdd, 0x1b, 0x39,
        0x6a, 0x5d, 0xf7, 0x30, 0xca, 0x8a, 0xfc, 0xf8, 0x28, 0x43, 0xc6, 0x22, 0x53, 0x37, 0xaa, 0xc7,
        0xfa, 0x40, 0x76, 0x04, 0xd0, 0x6b, 0x85, 0xe4, 0x71, 0x64, 0x9d, 0x6d, 0x3d, 0xba, 0x36, 0x72,
        0xd4, 0xbb, 0xee, 0x61, 0x95, 0x15, 0xf9, 0xf0, 0x50, 0x87, 0x8c, 0x44, 0xa6, 0x6f, 0x55, 0x8f,
        0xf4, 0x80, 0xec, 0x09, 0xa0, 0xd7, 0x0b, 0xc8, 0xe2, 0xc9, 0x3a, 0xda, 0x7b, 0x74, 0x6c, 0xe5,
        0xa9, 0x77, 0xdc, 0xc3, 0x2a, 0x2b, 0xf3, 0xe0, 0xa1, 0x0f, 0x18, 0x89, 0x4c, 0xde, 0xab, 0x1f,
        0xe9, 0x01, 0xd8, 0x13, 0x41, 0xae, 0x17, 0x91, 0xc5, 0x92, 0x75, 0xb4, 0xf6, 0xe8, 0xd9, 0xcb,
        0x52, 0xef, 0xb9, 0x86, 0x54, 0x57, 0xe7, 0xc1, 0x42, 0x1e, 0x31, 0x12, 0x99, 0xbd, 0x56, 0x3f,
        0xd2, 0x03, 0xb0, 0x26, 0x83, 0x5c, 0x2f, 0x23, 0x8b, 0x24, 0xeb, 0x69, 0xed, 0xd1, 0xb3, 0x96,
        0xa5, 0xdf, 0x73, 0x0c, 0xa8, 0xaf, 0xcf, 0x82, 0x84, 0x3c, 0x62, 0x25, 0x33, 0x7a, 0xac, 0x7f,
        0xa4, 0x07, 0x60, 0x4d, 0x06, 0xb8, 0x5e, 0x47, 0x16, 0x49, 0xd6, 0xd3, 0xdb, 0xa3, 0x67, 0x2d,
        0x4b, 0xbe, 0xe6, 0x19, 0x51, 0x5f, 0x9f, 0x05, 0x08, 0x78, 0xc4, 0x4a, 0x66, 0xf5, 0x58
    };
    std::vector<uint8_t> tx = cadu;
    uint8_t prev = 0;
    for (size_t off = 0; off + 1024 <= tx.size(); off += 1024) {
        for (size_t i = 0; i < 1020; ++i) {
            tx[off + 4 + i] ^= CCSDS_PN[i % 255];
        }
        for (size_t j = 0; j < 1024; ++j) {
            uint8_t in = tx[off + j];
            uint8_t out = 0;
            for (int b = 7; b >= 0; --b) {
                uint8_t bit = static_cast<uint8_t>((in >> b) & 1u);
                uint8_t s = static_cast<uint8_t>(bit ^ prev);
                prev = s;
                out |= static_cast<uint8_t>(s << b);
            }
            tx[off + j] = out;
        }
    }
    return tx;
}

void test_end_to_end_encoder(const std::string& bin_path) {
    const std::string p1 = "test_ch1.png";
    const std::string p3 = "test_ch3.png";
    const std::string p5 = "test_ch5.png";
    const std::string out_cadu = "test_out.cadu";
    const std::string out_tx = "test_out.bin";

    check(write_test_png(p1, 1568, 32, 101u), "write_test_png ch1");
    check(write_test_png(p3, 1568, 32, 203u), "write_test_png ch3");
    check(write_test_png(p5, 1568, 32, 305u), "write_test_png ch5");

    auto exp = build_exp_ref(correct_rs_primitive_polynomial_ccsds);

    for (int q : {20, 90, 100}) {
        std::string cmd_cadu = "\"" + bin_path + "\" --ch1 " + p1 + " --ch3 " + p3 + " --ch5 " + p5 +
                               " -q " + std::to_string(q) + " --mode cadu -o " + out_cadu;
        std::string cmd_tx = "\"" + bin_path + "\" --ch1 " + p1 + " --ch3 " + p3 + " --ch5 " + p5 +
                             " -q " + std::to_string(q) + " --mode tx -o " + out_tx;
        check(std::system(cmd_cadu.c_str()) == 0, "run lrpt_encoder cadu", "q=" + std::to_string(q));
        check(std::system(cmd_tx.c_str()) == 0, "run lrpt_encoder tx", "q=" + std::to_string(q));

        auto cadu = read_file_bytes(out_cadu);
        auto tx = read_file_bytes(out_tx);
        check(!cadu.empty() && (cadu.size() % 1024 == 0), "cadu frame alignment", "q=" + std::to_string(q));
        check(tx.size() == cadu.size(), "tx size matches cadu", "q=" + std::to_string(q));

        const size_t nframes = cadu.size() / 1024;
        for (size_t f = 0; f < nframes; ++f) {
            const uint8_t* fr = cadu.data() + f * 1024;
            check(fr[0] == 0x1A && fr[1] == 0xCF && fr[2] == 0xFC && fr[3] == 0x1D, "CADU ASM");
            check(fr[4] == 0x40 && fr[5] == 0x05, "CADU TFID");
            uint32_t mcfc = (static_cast<uint32_t>(fr[6]) << 16) |
                            (static_cast<uint32_t>(fr[7]) << 8) | fr[8];
            check(mcfc == (f & 0xFFFFFFu), "CADU MCFC");

            // Check all 4 interleaved RS(255,223) codewords against independent GF(2^8) syndromes
            for (int c = 0; c < 4; ++c) {
                std::array<uint8_t, 255> cw{};
                for (int i = 0; i < 223; ++i) cw[i] = fr[4 + i * 4 + c];
                for (int p = 0; p < 32; ++p) cw[223 + p] = fr[896 + p * 4 + c];
                for (int r = 0; r < 32; ++r) {
                    uint8_t root = exp[(11u * (112u + static_cast<unsigned>(r))) % 255u];
                    uint8_t syn = 0;
                    for (int i = 0; i < 255; ++i) {
                        syn = static_cast<uint8_t>(gf_mul_ref(syn, root, correct_rs_primitive_polynomial_ccsds) ^ cw[i]);
                    }
                    if (syn != 0) {
                        check(false, "CADU RS syndrome", "frame=" + std::to_string(f) + " c=" + std::to_string(c));
                        break;
                    }
                }
            }
        }

        // Check TX mode matches independent PRBS + bit-serial NRZ-M reference byte-for-byte
        auto tx_ref = cadu_to_tx_ref(cadu);
        check(tx == tx_ref, "TX stream matches independent PRBS+NRZ-M ref", "q=" + std::to_string(q));

        // Walk CCSDS space packets across MPDU stream to verify packet framing,
        // sequence continuity, and zero-filled partial-frame tail padding
        std::vector<uint8_t> mpdu;
        mpdu.reserve(nframes * 882);
        for (size_t f = 0; f < nframes; ++f) {
            const uint8_t* fr = cadu.data() + f * 1024;
            mpdu.insert(mpdu.end(), fr + 14, fr + 14 + 882);
        }
        const size_t expected_pkts = static_cast<size_t>(32 / 8) * (14 * 3 + 1); // 4 rows * 43 = 172
        size_t pos = 0;
        size_t pkt_seen = 0;
        uint16_t expected_seq = 0;
        while (pkt_seen < expected_pkts && pos + 6 <= mpdu.size()) {
            size_t in_frame = pos % 882;
            // Skip zero-padded end of frame when header did not fit
            uint16_t pw = static_cast<uint16_t>((mpdu[pos] << 8) | mpdu[pos + 1]);
            if (pw == 0 && in_frame > 0) {
                for (size_t z = pos; z < pos + (882 - in_frame); ++z) {
                    if (mpdu[z] != 0) {
                        check(false, "frame tail padding must be zero", "q=" + std::to_string(q));
                        break;
                    }
                }
                pos += (882 - in_frame);
                continue;
            }
            uint16_t apid = static_cast<uint16_t>(pw & 0x07FFu);
            bool has_sec = (pw & 0x0800u) != 0;
            uint16_t seqw = static_cast<uint16_t>((mpdu[pos + 2] << 8) | mpdu[pos + 3]);
            uint16_t pdl = static_cast<uint16_t>((mpdu[pos + 4] << 8) | mpdu[pos + 5]);
            check(apid == 64 || apid == 66 || apid == 68 || apid == 70, "valid APID");
            check((seqw & 0x3FFFu) == expected_seq, "monotonic 14-bit seq");
            expected_seq = static_cast<uint16_t>((expected_seq + 1u) & 0x3FFFu);
            if (has_sec) {
                check(mpdu[pos + 17] == 0xFF && mpdu[pos + 18] == 0xF0 && mpdu[pos + 19] == static_cast<uint8_t>(q),
                      "segment header quality");
            }
            pos += 6 + static_cast<size_t>(pdl) + 1;
            ++pkt_seen;
        }
        check(pkt_seen == expected_pkts, "expected packet count", "q=" + std::to_string(q));
        for (size_t z = pos; z < mpdu.size(); ++z) {
            if (mpdu[z] != 0) {
                check(false, "final frame tail padding must be zero", "q=" + std::to_string(q));
                break;
            }
        }
    }

    std::remove(p1.c_str());
    std::remove(p3.c_str());
    std::remove(p5.c_str());
    std::remove(out_cadu.c_str());
    std::remove(out_tx.c_str());
}

} // namespace

int main(int argc, char** argv) {
    // 1. CCSDS RS(255,223) (nroots = 32, exercises gen_mul64 fast path)
    test_rs_config("RS(255,223) CCSDS", correct_rs_primitive_polynomial_ccsds, 112, 11, 32);

    // 2. Non-32 nroots (exercises general gen_mul LFSR path)
    test_rs_config("RS(255,239) QR/0x11d", correct_rs_primitive_polynomial_8_4_3_2_0, 1, 1, 16);
    test_rs_config("RS(255,253) nroots=2", correct_rs_primitive_polynomial_8_4_3_2_0, 1, 1, 2);

    // 3. End-to-end lrpt_encoder binary check (if binary path passed as argv[1])
    if (argc > 1 && argv[1][0] != '\0') {
        test_end_to_end_encoder(argv[1]);
    }

    if (g_failures != 0) {
        std::cerr << "FAILED: " << g_failures << " check(s)\n";
        return 1;
    }
    std::cout << "PASS: all RS and LRPT encoder checks passed\n";
    return 0;
}

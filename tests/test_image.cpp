#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "millrace/image.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

std::uint32_t be32(const std::vector<std::uint8_t>& b, std::size_t at) {
    return (static_cast<std::uint32_t>(b[at]) << 24) | (static_cast<std::uint32_t>(b[at + 1]) << 16) |
           (static_cast<std::uint32_t>(b[at + 2]) << 8) | static_cast<std::uint32_t>(b[at + 3]);
}

Image gradient(int w, int h) {
    Image img(w, h);
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            img.set(x, y, static_cast<std::uint8_t>(x & 255), static_cast<std::uint8_t>(y & 255),
                    static_cast<std::uint8_t>((x * 7 + y * 13) & 255));
        }
    }
    return img;
}

}  // namespace

TEST(image_checksums_match_published_vectors) {
    const std::string a = "123456789";
    CHECK(crc32(reinterpret_cast<const std::uint8_t*>(a.data()), a.size()) == 0xCBF43926u);
    const std::string b = "Wikipedia";
    CHECK(adler32(reinterpret_cast<const std::uint8_t*>(b.data()), b.size()) == 0x11E60398u);
}

// Walk the chunks, check every CRC, then inflate the stored blocks by hand
// and compare with the scanlines. 200 x 120 needs more than one block.
TEST(image_png_round_trips) {
    const Image img = gradient(200, 120);
    const std::vector<std::uint8_t> png = encode_png(img);
    const std::uint8_t sig[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
    for (std::size_t k = 0; k < 8u; ++k) CHECK(png[k] == sig[k]);

    std::vector<std::uint8_t> idat;
    std::vector<std::string> types;
    std::size_t at = 8;
    while (at + 12u <= png.size()) {
        const std::size_t len = be32(png, at);
        const std::string type(png.begin() + static_cast<std::ptrdiff_t>(at + 4u),
                               png.begin() + static_cast<std::ptrdiff_t>(at + 8u));
        CHECK(be32(png, at + 8u + len) == crc32(png.data() + at + 4u, len + 4u));
        if (type == "IHDR") {
            CHECK(len == 13u);
            CHECK(be32(png, at + 8u) == 200u);
            CHECK(be32(png, at + 12u) == 120u);
            CHECK(png[at + 16u] == 8 && png[at + 17u] == 2);
        }
        if (type == "IDAT") idat.assign(png.begin() + static_cast<std::ptrdiff_t>(at + 8u),
                                        png.begin() + static_cast<std::ptrdiff_t>(at + 8u + len));
        types.push_back(type);
        at += 12u + len;
    }
    CHECK(at == png.size());
    CHECK(types.size() == 3u && types[0] == "IHDR" && types[1] == "IDAT" && types[2] == "IEND");

    CHECK(idat[0] == 0x78);
    CHECK(((static_cast<unsigned>(idat[0]) << 8) | idat[1]) % 31u == 0u);
    std::vector<std::uint8_t> raw;
    std::size_t pos = 2;
    int blocks = 0;
    bool last = false;
    while (!last && pos + 5u <= idat.size()) {
        last = (idat[pos] & 1u) != 0u;
        CHECK((idat[pos] >> 1) == 0);  // stored block
        const unsigned len = idat[pos + 1u] | (static_cast<unsigned>(idat[pos + 2u]) << 8);
        const unsigned nlen = idat[pos + 3u] | (static_cast<unsigned>(idat[pos + 4u]) << 8);
        CHECK((len ^ nlen) == 0xFFFFu);
        pos += 5u;
        for (unsigned k = 0; k < len; ++k) raw.push_back(idat[pos + k]);
        pos += len;
        ++blocks;
    }
    CHECK(last);
    CHECK(blocks == 2);
    CHECK(pos + 4u == idat.size());
    CHECK(be32(idat, pos) == adler32(raw.data(), raw.size()));
    CHECK(raw.size() == 120u * (200u * 3u + 1u));
    bool same = raw.size() == 120u * 601u;
    for (std::size_t y = 0; same && y < 120u; ++y) {
        if (raw[y * 601u] != 0) same = false;
        for (std::size_t k = 0; same && k < 600u; ++k) {
            if (raw[y * 601u + 1u + k] != img.rgb[y * 600u + k]) same = false;
        }
    }
    CHECK(same);
}

// A stored block holds at most 65535 bytes. 28 x 771 pixels give exactly
// 65535 bytes of scanlines (one block); 5 x 4096 give 65536 (two blocks, the
// second with a single byte).
TEST(image_png_block_boundaries) {
    const int sizes[2][3] = {{28, 771, 1}, {5, 4096, 2}};
    for (int c = 0; c < 2; ++c) {
        const Image img = gradient(sizes[c][0], sizes[c][1]);
        const std::vector<std::uint8_t> png = encode_png(img);
        // signature 8, IHDR 25, then the IDAT length at 33 and its body at 41.
        const std::size_t idat_len = be32(png, 33u);
        const std::size_t raw_len = static_cast<std::size_t>(sizes[c][1]) *
                                    (static_cast<std::size_t>(sizes[c][0]) * 3u + 1u);
        CHECK(png[37] == 'I' && png[38] == 'D' && png[39] == 'A' && png[40] == 'T');
        std::size_t pos = 41u + 2u;
        std::size_t total = 0;
        int blocks = 0;
        bool last = false;
        while (!last && pos + 5u <= 41u + idat_len) {
            last = (png[pos] & 1u) != 0u;
            const std::size_t len = png[pos + 1u] | (static_cast<std::size_t>(png[pos + 2u]) << 8);
            total += len;
            pos += 5u + len;
            ++blocks;
        }
        CHECK(last);
        CHECK(blocks == sizes[c][2]);
        CHECK(total == raw_len);
        CHECK(pos + 4u == 41u + idat_len);
        CHECK(png.size() == 41u + idat_len + 4u + 12u);
    }
}

TEST(image_ppm_has_header_and_pixels) {
    const Image img = gradient(5, 3);
    const std::vector<std::uint8_t> ppm = encode_ppm(img);
    const std::string head = "P6\n5 3\n255\n";
    CHECK(ppm.size() == head.size() + 45u);
    CHECK(std::string(ppm.begin(), ppm.begin() + static_cast<std::ptrdiff_t>(head.size())) == head);
    CHECK(ppm.back() == img.rgb.back());
}

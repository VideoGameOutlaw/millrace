#include "millrace/image.hpp"

#include <cmath>
#include <cstdio>
#include <string>

namespace millrace {

Image::Image(int w, int h)
    : width(w), height(h), rgb(static_cast<std::size_t>(w) * static_cast<std::size_t>(h) * 3u, 0) {}

void Image::set(int x, int y, std::uint8_t r, std::uint8_t g, std::uint8_t b) {
    if (x < 0 || y < 0 || x >= width || y >= height) return;
    const std::size_t k =
        (static_cast<std::size_t>(y) * static_cast<std::size_t>(width) + static_cast<std::size_t>(x)) * 3u;
    rgb[k] = r;
    rgb[k + 1] = g;
    rgb[k + 2] = b;
}

std::uint32_t crc32(const std::uint8_t* data, std::size_t n) {
    std::uint32_t c = 0xFFFFFFFFu;
    for (std::size_t i = 0; i < n; ++i) {
        c ^= data[i];
        for (int k = 0; k < 8; ++k) {
            c = (c & 1u) ? (c >> 1) ^ 0xEDB88320u : c >> 1;
        }
    }
    return c ^ 0xFFFFFFFFu;
}

std::uint32_t adler32(const std::uint8_t* data, std::size_t n) {
    std::uint32_t a = 1u;
    std::uint32_t b = 0u;
    for (std::size_t i = 0; i < n; ++i) {
        a = (a + data[i]) % 65521u;
        b = (b + a) % 65521u;
    }
    return (b << 16) | a;
}

std::vector<std::uint8_t> encode_ppm(const Image& img) {
    std::string head = "P6\n";
    head += std::to_string(img.width);
    head += ' ';
    head += std::to_string(img.height);
    head += "\n255\n";
    std::vector<std::uint8_t> out(head.begin(), head.end());
    out.insert(out.end(), img.rgb.begin(), img.rgb.end());
    return out;
}

namespace {

void put_u32(std::vector<std::uint8_t>& out, std::uint32_t v) {
    out.push_back(static_cast<std::uint8_t>((v >> 24) & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((v >> 16) & 0xFFu));
    out.push_back(static_cast<std::uint8_t>((v >> 8) & 0xFFu));
    out.push_back(static_cast<std::uint8_t>(v & 0xFFu));
}

void put_chunk(std::vector<std::uint8_t>& out, const char* type,
               const std::vector<std::uint8_t>& body) {
    put_u32(out, static_cast<std::uint32_t>(body.size()));
    std::vector<std::uint8_t> tagged;
    tagged.reserve(body.size() + 4u);
    for (int k = 0; k < 4; ++k) tagged.push_back(static_cast<std::uint8_t>(type[k]));
    tagged.insert(tagged.end(), body.begin(), body.end());
    out.insert(out.end(), tagged.begin(), tagged.end());
    put_u32(out, crc32(tagged.data(), tagged.size()));
}

}  // namespace

std::vector<std::uint8_t> encode_png(const Image& img) {
    const std::size_t w = static_cast<std::size_t>(img.width);
    const std::size_t h = static_cast<std::size_t>(img.height);
    // Scanlines, each with filter type 0 in front.
    std::vector<std::uint8_t> raw;
    raw.reserve(h * (w * 3u + 1u));
    for (std::size_t y = 0; y < h; ++y) {
        raw.push_back(0);
        const std::size_t row = y * w * 3u;
        for (std::size_t k = 0; k < w * 3u; ++k) raw.push_back(img.rgb[row + k]);
    }
    // zlib stream made of stored (uncompressed) deflate blocks.
    std::vector<std::uint8_t> z;
    z.push_back(0x78);
    z.push_back(0x01);
    std::size_t pos = 0;
    do {
        std::size_t len = raw.size() - pos;
        if (len > 65535u) len = 65535u;
        const bool last = pos + len == raw.size();
        z.push_back(last ? 1 : 0);
        z.push_back(static_cast<std::uint8_t>(len & 0xFFu));
        z.push_back(static_cast<std::uint8_t>((len >> 8) & 0xFFu));
        z.push_back(static_cast<std::uint8_t>(~len & 0xFFu));
        z.push_back(static_cast<std::uint8_t>((~len >> 8) & 0xFFu));
        for (std::size_t k = 0; k < len; ++k) z.push_back(raw[pos + k]);
        pos += len;
    } while (pos < raw.size());
    put_u32(z, adler32(raw.data(), raw.size()));

    static const std::uint8_t signature[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
    std::vector<std::uint8_t> out(signature, signature + 8);
    std::vector<std::uint8_t> ihdr;
    put_u32(ihdr, static_cast<std::uint32_t>(img.width));
    put_u32(ihdr, static_cast<std::uint32_t>(img.height));
    ihdr.push_back(8);  // bit depth
    ihdr.push_back(2);  // colour type: RGB
    ihdr.push_back(0);
    ihdr.push_back(0);
    ihdr.push_back(0);
    put_chunk(out, "IHDR", ihdr);
    put_chunk(out, "IDAT", z);
    put_chunk(out, "IEND", std::vector<std::uint8_t>());
    return out;
}

bool write_file(const std::string& path, const std::vector<std::uint8_t>& bytes) {
    std::FILE* f = std::fopen(path.c_str(), "wb");
    if (f == nullptr) return false;
    const std::size_t n = bytes.empty() ? 0u : std::fwrite(bytes.data(), 1u, bytes.size(), f);
    const bool ok = std::fclose(f) == 0 && n == bytes.size();
    return ok;
}

Image render(const Sim& sim, int scale, double speed_scale) {
    const int w = sim.cfg.nx * scale;
    const int h = sim.cfg.ny * scale;
    const double dx = sim.cfg.dx;
    const double px = dx / static_cast<double>(scale);
    Image img(w, h);
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            const double wx = (static_cast<double>(x) + 0.5) * px;
            const double wy = (static_cast<double>(h - 1 - y) + 0.5) * px;
            const bool solid = sample_nodes(sim.solid_phi, dx, wx, wy) < 0.0;
            if (solid) {
                img.set(x, y, 92, 84, 72);
            } else {
                img.set(x, y, 16, 20, 28);
            }
        }
    }
    const int radius = scale >= 6 ? scale / 3 : 1;
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        const double x = sim.particles.x[p];
        const double y = sim.particles.y[p];
        if (!(x >= 0.0 && x <= sim.width() && y >= 0.0 && y <= sim.height())) continue;
        const double vx = sim.particles.vx[p];
        const double vy = sim.particles.vy[p];
        double t = std::sqrt(vx * vx + vy * vy) / speed_scale;
        if (!(t < 1.0)) t = 1.0;  // also catches NaN
        const std::uint8_t r = static_cast<std::uint8_t>(30.0 + 210.0 * t);
        const std::uint8_t g = static_cast<std::uint8_t>(110.0 + 135.0 * t);
        const std::uint8_t b = static_cast<std::uint8_t>(215.0 + 40.0 * t);
        const int cx = static_cast<int>(x / px);
        const int cy = h - 1 - static_cast<int>(y / px);
        for (int oy = -radius; oy <= radius; ++oy) {
            for (int ox = -radius; ox <= radius; ++ox) {
                if (ox * ox + oy * oy > radius * radius) continue;
                img.set(cx + ox, cy + oy, r, g, b);
            }
        }
    }
    return img;
}

}  // namespace millrace

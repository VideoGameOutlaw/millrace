// RGB images, PPM and PNG writers (own encoder, stored deflate blocks), and
// the particle renderer used by the command-line tool.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "millrace/sim.hpp"

namespace millrace {

struct Image {
    int width = 0;
    int height = 0;
    std::vector<std::uint8_t> rgb;  // row-major, top row first

    Image() = default;
    Image(int w, int h);
    void set(int x, int y, std::uint8_t r, std::uint8_t g, std::uint8_t b);
};

std::uint32_t crc32(const std::uint8_t* data, std::size_t n);
std::uint32_t adler32(const std::uint8_t* data, std::size_t n);

std::vector<std::uint8_t> encode_ppm(const Image& img);
std::vector<std::uint8_t> encode_png(const Image& img);
bool write_file(const std::string& path, const std::vector<std::uint8_t>& bytes);

// Draws solids and particles (coloured by speed) at `scale` pixels per cell.
Image render(const Sim& sim, int scale, double speed_scale);

}  // namespace millrace

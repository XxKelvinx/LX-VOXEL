#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <iosfwd>
#include <string>
#include <utility>
#include <vector>

namespace lxvoxel::metadata {

enum class Field : uint16_t {
    title = 1,
    artist = 2,
    album = 3,
    album_artist = 4,
    genre = 5,
    date = 6,
    track_number = 7,
    track_total = 8,
    disc_number = 9,
    disc_total = 10,
    composer = 11,
    comment = 12,
    copyright = 13,
    encoder = 14,
    cover_art = 0x100,
    ext_inf = 0x200,  // binary: INF trailer, noise fill + band energy correction + TNS parameters (see src/ext/inf.hpp)
    ext_ps = 0x201    // binary: parametric stereo of the mono core (v0.57, see src/ext/ps.hpp)
};

struct TextEntry {
    Field field{};
    std::string value;
};

struct CoverArt {
    uint32_t picture_type = 3;
    uint32_t width = 0;
    uint32_t height = 0;
    uint32_t depth = 0;
    uint32_t colors = 0;
    std::string mime_type;
    std::string description;
    std::vector<uint8_t> data;
};

struct Metadata {
    std::vector<TextEntry> text;
    CoverArt cover;
    bool has_cover = false;
    // v0.65: every text tag of the source under its Vorbis-comment key, in order (also keys without a Field), and
    // every picture. The .voxel container stores all of them; `text` and `cover` stay the single-value view.
    std::vector<std::pair<std::string, std::string>> tags;
    std::vector<CoverArt> pictures;
    std::vector<uint8_t> ext_inf;   // empty = not present
    std::vector<uint8_t> ext_ps;    // v0.57, empty = not present
    uint64_t audio_bytes = 0;
    uint32_t average_bitrate_bps = 0;

    const std::string* find(Field field) const noexcept;
    void set(Field field, std::string value);
};

// Writes a metadata block and its fixed EOF locator. The locator is written
// even for empty metadata so the exact encoded-audio size remains available.
uint64_t write_trailer(FILE* file, uint64_t audio_bytes, const Metadata& metadata);
// Metadata block + EOF locator as bytes (what write_trailer writes).
std::vector<uint8_t> trailer_bytes(uint64_t audio_bytes, const Metadata& metadata);
// In-memory .voxel: the path "-" writes here (vox_beta::Writer) and decode_file("-") reads from here,
// so benchmark pipes never touch the disk.
std::string& memory_vox();

// Invalid or absent optional metadata never makes otherwise valid audio fail.
Metadata read_vox(const std::filesystem::path& path,
                  uint64_t samples_per_channel,
                  uint32_t sample_rate) noexcept;
Metadata read_vox(std::istream& input,
                  uint64_t samples_per_channel,
                  uint32_t sample_rate) noexcept;

// Imports native FLAC VORBIS_COMMENT and PICTURE blocks without transcoding or
// interpreting image bytes. An ID3v2 tag in front of the FLAC signature is skipped.
Metadata read_flac(const std::filesystem::path& path);

// One text tag under its Vorbis-comment key (TITLE, ARTIST, ALBUM, DATE, ...); unknown keys are ignored.
// Used for the tags of WAV and AIFF input.
void import_tag(Metadata& metadata, const std::string& key, const std::string& value);

// ID3v2.2, 2.3 and 2.4 (WAV/AIFF "id3 " chunks, an ID3 tag in front of a FLAC stream): text frames under
// Vorbis-comment keys (TIT2 TITLE, TPE1 ARTIST, TALB ALBUM, TRCK TRACKNUMBER, TXXX:NAME NAME, ...), COMM, and APIC
// pictures. Damage ends the import quietly.
void read_id3v2(const uint8_t* data, size_t size, Metadata& metadata);

} // namespace lxvoxel::metadata

#include "metadata/metadata.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <utility>

namespace lxvoxel::metadata {
namespace {

constexpr uint32_t block_magic = 0x444d584cU;  // "LXMD"
constexpr uint32_t footer_magic = 0x464d584cU; // "LXMF"
constexpr uint16_t metadata_version = 1;
constexpr uint64_t max_metadata_bytes = 128ULL * 1024ULL * 1024ULL;
constexpr uint32_t max_entries = 1024;

#pragma pack(push, 1)
struct BlockHeader {
    uint32_t magic = block_magic;
    uint16_t version = metadata_version;
    uint16_t header_bytes = sizeof(BlockHeader);
    uint32_t entry_count = 0;
    uint32_t reserved = 0;
};

struct EntryHeader {
    uint16_t type = 0;
    uint16_t flags = 0;
    uint32_t byte_count = 0;
};

struct CoverHeader {
    uint32_t picture_type = 3;
    uint32_t width = 0;
    uint32_t height = 0;
    uint32_t depth = 0;
    uint32_t colors = 0;
    uint32_t mime_bytes = 0;
    uint32_t description_bytes = 0;
    uint32_t image_bytes = 0;
};

struct Footer {
    uint32_t magic = footer_magic;
    uint16_t version = metadata_version;
    uint16_t footer_bytes = sizeof(Footer);
    uint64_t metadata_offset = 0;
    uint64_t metadata_bytes = 0;
    uint32_t crc32 = 0;
    uint32_t reserved = 0;
};
#pragma pack(pop)

static_assert(sizeof(BlockHeader) == 16);
static_assert(sizeof(EntryHeader) == 8);
static_assert(sizeof(CoverHeader) == 32);
static_assert(sizeof(Footer) == 32);

uint32_t crc32(const uint8_t* data, size_t size) noexcept {
    uint32_t crc = 0xffffffffU;
    for (size_t i = 0; i < size; ++i) {
        crc ^= data[i];
        for (unsigned bit = 0; bit < 8; ++bit) {
            const uint32_t mask = uint32_t(0) - (crc & 1U);
            crc = (crc >> 1U) ^ (0xedb88320U & mask);
        }
    }
    return ~crc;
}

template<class T>
void append_pod(std::vector<uint8_t>& out, const T& value) {
    const auto* first = reinterpret_cast<const uint8_t*>(&value);
    out.insert(out.end(), first, first + sizeof(value));
}

template<class T>
bool read_pod(const uint8_t*& cursor, const uint8_t* end, T& value) noexcept {
    if (size_t(end - cursor) < sizeof(value)) return false;
    std::memcpy(&value, cursor, sizeof(value));
    cursor += sizeof(value);
    return true;
}

uint32_t read_le32(const uint8_t*& cursor, const uint8_t* end) {
    if (size_t(end - cursor) < 4) throw std::runtime_error("truncated FLAC metadata");
    const uint32_t value = uint32_t(cursor[0]) | (uint32_t(cursor[1]) << 8U)
        | (uint32_t(cursor[2]) << 16U) | (uint32_t(cursor[3]) << 24U);
    cursor += 4;
    return value;
}

uint32_t read_be32(const uint8_t*& cursor, const uint8_t* end) {
    if (size_t(end - cursor) < 4) throw std::runtime_error("truncated FLAC picture");
    const uint32_t value = (uint32_t(cursor[0]) << 24U) | (uint32_t(cursor[1]) << 16U)
        | (uint32_t(cursor[2]) << 8U) | uint32_t(cursor[3]);
    cursor += 4;
    return value;
}

std::string ascii_upper(std::string value) {
    for (char& ch : value) ch = char(std::toupper(static_cast<unsigned char>(ch)));
    return value;
}

void import_comment(Metadata& metadata, std::string entry) {
    const size_t equals = entry.find('=');
    if (equals == std::string::npos || equals == 0) return;
    const std::string key = ascii_upper(entry.substr(0, equals));
    std::string value = entry.substr(equals + 1);
    if (value.empty()) return;
    // every tag goes to the container as it is; pictures inside comments are not text
    if (key != "METADATA_BLOCK_PICTURE" && key != "COVERART" && key != "COVERARTMIME")
        metadata.tags.emplace_back(key, value);

    Field field{};
    bool known = true;
    if (key == "TITLE") field = Field::title;
    else if (key == "ARTIST") field = Field::artist;
    else if (key == "ALBUM") field = Field::album;
    else if (key == "ALBUMARTIST" || key == "ALBUM ARTIST") field = Field::album_artist;
    else if (key == "GENRE") field = Field::genre;
    else if (key == "DATE" || key == "YEAR") field = Field::date;
    else if (key == "TRACKNUMBER") field = Field::track_number;
    else if (key == "TRACKTOTAL" || key == "TOTALTRACKS") field = Field::track_total;
    else if (key == "DISCNUMBER") field = Field::disc_number;
    else if (key == "DISCTOTAL" || key == "TOTALDISCS") field = Field::disc_total;
    else if (key == "COMPOSER") field = Field::composer;
    else if (key == "COMMENT" || key == "DESCRIPTION") field = Field::comment;
    else if (key == "COPYRIGHT") field = Field::copyright;
    else if (key == "ENCODER") field = Field::encoder;
    else known = false;

    // Keep the first value. It is deterministic and matches the single-value
    // fields exposed by Windows MediaStreamSource.
    if (known && metadata.find(field) == nullptr) metadata.set(field, std::move(value));
}

CoverArt parse_flac_picture(const uint8_t* data, size_t size) {
    const uint8_t* cursor = data;
    const uint8_t* end = data + size;
    CoverArt cover;
    cover.picture_type = read_be32(cursor, end);
    const uint32_t mime_size = read_be32(cursor, end);
    if (mime_size > size_t(end - cursor)) throw std::runtime_error("invalid FLAC picture MIME length");
    cover.mime_type.assign(reinterpret_cast<const char*>(cursor), mime_size);
    cursor += mime_size;
    const uint32_t description_size = read_be32(cursor, end);
    if (description_size > size_t(end - cursor)) throw std::runtime_error("invalid FLAC picture description length");
    cover.description.assign(reinterpret_cast<const char*>(cursor), description_size);
    cursor += description_size;
    cover.width = read_be32(cursor, end);
    cover.height = read_be32(cursor, end);
    cover.depth = read_be32(cursor, end);
    cover.colors = read_be32(cursor, end);
    const uint32_t image_size = read_be32(cursor, end);
    if (image_size > size_t(end - cursor) || image_size != size_t(end - cursor))
        throw std::runtime_error("invalid FLAC picture data length");
    if (cover.mime_type == "-->") throw std::runtime_error("linked FLAC pictures are not embedded cover art");
    cover.data.assign(cursor, end);
    return cover;
}

uint32_t calculate_bitrate(uint64_t audio_bytes,
                           uint64_t samples_per_channel,
                           uint32_t sample_rate) noexcept {
    if (samples_per_channel == 0 || sample_rate == 0) return 0;
    const long double value = (static_cast<long double>(audio_bytes) * 8.0L
        * static_cast<long double>(sample_rate))
        / static_cast<long double>(samples_per_channel);
    if (!(value > 0.0L)) return 0;
    if (value >= static_cast<long double>(std::numeric_limits<uint32_t>::max()))
        return std::numeric_limits<uint32_t>::max();
    return uint32_t(std::llround(value));
}

} // namespace

const std::string* Metadata::find(Field field) const noexcept {
    const auto it = std::find_if(text.begin(), text.end(),
        [field](const TextEntry& entry) { return entry.field == field; });
    return it == text.end() ? nullptr : &it->value;
}

void Metadata::set(Field field, std::string value) {
    const auto it = std::find_if(text.begin(), text.end(),
        [field](const TextEntry& entry) { return entry.field == field; });
    if (it == text.end()) text.push_back({field, std::move(value)});
    else it->value = std::move(value);
}

std::string& memory_vox() { static std::string buffer; return buffer; }

std::vector<uint8_t> trailer_bytes(uint64_t audio_bytes, const Metadata& metadata) {
    if (metadata.text.size() > max_entries) throw std::runtime_error("too many metadata fields");

    BlockHeader block_header;
    block_header.entry_count = uint32_t(metadata.text.size()) + (metadata.has_cover ? 1U : 0U) + (metadata.ext_inf.empty() ? 0U : 1U) + (metadata.ext_ps.empty() ? 0U : 1U);
    std::vector<uint8_t> block;
    block.reserve(sizeof(BlockHeader) + metadata.text.size() * 32U
        + (metadata.has_cover ? metadata.cover.data.size() + sizeof(CoverHeader) + 64U : 0U));
    append_pod(block, block_header);

    for (const auto& text : metadata.text) {
        if (text.value.size() > std::numeric_limits<uint32_t>::max())
            throw std::runtime_error("metadata text is too large");
        EntryHeader entry;
        entry.type = uint16_t(text.field);
        entry.flags = 1; // UTF-8 text
        entry.byte_count = uint32_t(text.value.size());
        append_pod(block, entry);
        block.insert(block.end(), text.value.begin(), text.value.end());
    }

    if (metadata.has_cover) {
        const auto& cover = metadata.cover;
        if (cover.mime_type.size() > std::numeric_limits<uint32_t>::max()
            || cover.description.size() > std::numeric_limits<uint32_t>::max()
            || cover.data.size() > std::numeric_limits<uint32_t>::max())
            throw std::runtime_error("cover art is too large");
        const uint64_t payload_size = sizeof(CoverHeader) + cover.mime_type.size()
            + cover.description.size() + cover.data.size();
        if (payload_size > std::numeric_limits<uint32_t>::max())
            throw std::runtime_error("cover art payload is too large");
        EntryHeader entry;
        entry.type = uint16_t(Field::cover_art);
        entry.byte_count = uint32_t(payload_size);
        append_pod(block, entry);
        CoverHeader cover_header;
        cover_header.picture_type = cover.picture_type;
        cover_header.width = cover.width;
        cover_header.height = cover.height;
        cover_header.depth = cover.depth;
        cover_header.colors = cover.colors;
        cover_header.mime_bytes = uint32_t(cover.mime_type.size());
        cover_header.description_bytes = uint32_t(cover.description.size());
        cover_header.image_bytes = uint32_t(cover.data.size());
        append_pod(block, cover_header);
        block.insert(block.end(), cover.mime_type.begin(), cover.mime_type.end());
        block.insert(block.end(), cover.description.begin(), cover.description.end());
        block.insert(block.end(), cover.data.begin(), cover.data.end());
    }

    if (!metadata.ext_inf.empty()) {
        if (metadata.ext_inf.size() > std::numeric_limits<uint32_t>::max())
            throw std::runtime_error("INF extension is too large");
        EntryHeader entry;
        entry.type = uint16_t(Field::ext_inf);
        entry.flags = 0;
        entry.byte_count = uint32_t(metadata.ext_inf.size());
        append_pod(block, entry);
        block.insert(block.end(), metadata.ext_inf.begin(), metadata.ext_inf.end());
    }

    if (!metadata.ext_ps.empty()) {
        if (metadata.ext_ps.size() > std::numeric_limits<uint32_t>::max())
            throw std::runtime_error("PS extension is too large");
        EntryHeader entry;
        entry.type = uint16_t(Field::ext_ps);
        entry.flags = 0;
        entry.byte_count = uint32_t(metadata.ext_ps.size());
        append_pod(block, entry);
        block.insert(block.end(), metadata.ext_ps.begin(), metadata.ext_ps.end());
    }

    if (block.size() > max_metadata_bytes) throw std::runtime_error("metadata block exceeds 128 MiB");
    Footer footer;
    footer.metadata_offset = audio_bytes;
    footer.metadata_bytes = block.size();
    footer.crc32 = crc32(block.data(), block.size());
    append_pod(block, footer);
    return block;
}

uint64_t write_trailer(FILE* file, uint64_t audio_bytes, const Metadata& metadata) {
    if (!file) throw std::runtime_error("null metadata output file");
    const auto trailer = trailer_bytes(audio_bytes, metadata);
    if (std::fwrite(trailer.data(), 1, trailer.size(), file) != trailer.size())
        throw std::runtime_error("metadata trailer write failed");
    return uint64_t(trailer.size());
}

Metadata read_vox(const std::filesystem::path& path,
                  uint64_t samples_per_channel,
                  uint32_t sample_rate) noexcept {
    try {
        std::ifstream input(path, std::ios::binary);
        if (!input) return Metadata{};
        return read_vox(input, samples_per_channel, sample_rate);
    } catch (...) {
        return Metadata{};
    }
}

Metadata read_vox(std::istream& input,
                  uint64_t samples_per_channel,
                  uint32_t sample_rate) noexcept {
    Metadata metadata;
    try {
        input.clear();
        input.seekg(0, std::ios::end);
        if (!input) return metadata;
        const std::streamoff end_position = input.tellg();
        if (end_position < 0) return metadata;
        const uint64_t file_bytes = uint64_t(end_position);
        metadata.audio_bytes = file_bytes;
        if (file_bytes < sizeof(Footer)) {
            metadata.average_bitrate_bps = calculate_bitrate(file_bytes, samples_per_channel, sample_rate);
            return metadata;
        }

        Footer footer{};
        input.seekg(std::streamoff(file_bytes - sizeof(Footer)), std::ios::beg);
        input.read(reinterpret_cast<char*>(&footer), sizeof(footer));
        if (!input || footer.magic != footer_magic || footer.version != metadata_version
            || footer.footer_bytes != sizeof(Footer) || footer.metadata_bytes < sizeof(BlockHeader)
            || footer.metadata_bytes > max_metadata_bytes
            || footer.metadata_offset > file_bytes - sizeof(Footer)
            || footer.metadata_bytes != file_bytes - sizeof(Footer) - footer.metadata_offset) {
            metadata.average_bitrate_bps = calculate_bitrate(file_bytes, samples_per_channel, sample_rate);
            return metadata;
        }

        std::vector<uint8_t> block(size_t(footer.metadata_bytes));
        input.seekg(std::streamoff(footer.metadata_offset), std::ios::beg);
        input.read(reinterpret_cast<char*>(block.data()), std::streamsize(block.size()));
        if (!input || crc32(block.data(), block.size()) != footer.crc32) {
            metadata.average_bitrate_bps = calculate_bitrate(file_bytes, samples_per_channel, sample_rate);
            return metadata;
        }

        const uint8_t* cursor = block.data();
        const uint8_t* end = cursor + block.size();
        BlockHeader block_header{};
        if (!read_pod(cursor, end, block_header) || block_header.magic != block_magic
            || block_header.version != metadata_version || block_header.header_bytes != sizeof(BlockHeader)
            || block_header.entry_count > max_entries) {
            metadata.average_bitrate_bps = calculate_bitrate(file_bytes, samples_per_channel, sample_rate);
            return metadata;
        }

        Metadata parsed;
        parsed.audio_bytes = footer.metadata_offset;
        for (uint32_t index = 0; index < block_header.entry_count; ++index) {
            EntryHeader entry{};
            if (!read_pod(cursor, end, entry) || entry.byte_count > size_t(end - cursor))
                throw std::runtime_error("invalid LX-VOXEL metadata entry");
            const uint8_t* entry_end = cursor + entry.byte_count;
            const Field field = Field(entry.type);
            if (field == Field::ext_inf && (entry.flags & 1U) == 0U) {
                parsed.ext_inf.assign(cursor, entry_end);
            } else if (field == Field::ext_ps && (entry.flags & 1U) == 0U) {
                parsed.ext_ps.assign(cursor, entry_end);
            } else if ((entry.flags & 1U) != 0U && field != Field::cover_art) {
                parsed.text.push_back({field,
                    std::string(reinterpret_cast<const char*>(cursor), entry.byte_count)});
            } else if (field == Field::cover_art) {
                CoverHeader cover_header{};
                if (!read_pod(cursor, entry_end, cover_header))
                    throw std::runtime_error("invalid LX-VOXEL cover header");
                const uint64_t variable_bytes = uint64_t(cover_header.mime_bytes)
                    + cover_header.description_bytes + cover_header.image_bytes;
                if (variable_bytes != uint64_t(entry_end - cursor))
                    throw std::runtime_error("invalid LX-VOXEL cover lengths");
                parsed.cover.picture_type = cover_header.picture_type;
                parsed.cover.width = cover_header.width;
                parsed.cover.height = cover_header.height;
                parsed.cover.depth = cover_header.depth;
                parsed.cover.colors = cover_header.colors;
                parsed.cover.mime_type.assign(reinterpret_cast<const char*>(cursor), cover_header.mime_bytes);
                cursor += cover_header.mime_bytes;
                parsed.cover.description.assign(reinterpret_cast<const char*>(cursor), cover_header.description_bytes);
                cursor += cover_header.description_bytes;
                parsed.cover.data.assign(cursor, cursor + cover_header.image_bytes);
                parsed.has_cover = !parsed.cover.data.empty();
            }
            cursor = entry_end;
        }
        if (cursor != end) throw std::runtime_error("LX-VOXEL metadata block has trailing bytes");
        parsed.average_bitrate_bps = calculate_bitrate(
            parsed.audio_bytes, samples_per_channel, sample_rate);
        return parsed;
    } catch (...) {
        metadata.average_bitrate_bps = calculate_bitrate(
            metadata.audio_bytes, samples_per_channel, sample_rate);
        return metadata;
    }
}

void import_tag(Metadata& metadata, const std::string& key, const std::string& value) {
    import_comment(metadata, key + "=" + value);
}

Metadata read_flac(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open FLAC input");
    std::vector<uint8_t> id3_tag;
    {   // ID3v2 tag in front of the stream (written by some taggers): used only if the FLAC has no comments
        std::array<uint8_t, 10> id3{};
        input.read(reinterpret_cast<char*>(id3.data()), id3.size());
        std::streamoff start = 0;
        if (input && id3[0] == 'I' && id3[1] == 'D' && id3[2] == '3' && ((id3[6] | id3[7] | id3[8] | id3[9]) & 0x80U) == 0)
            start = 10 + ((std::streamoff(id3[6]) << 21) | (std::streamoff(id3[7]) << 14)
                | (std::streamoff(id3[8]) << 7) | std::streamoff(id3[9])) + ((id3[5] & 0x10U) ? 10 : 0);
        if (start > 0 && start <= (std::streamoff(64) << 20)) {
            id3_tag.resize(size_t(start));
            input.clear();
            input.seekg(0, std::ios::beg);
            input.read(reinterpret_cast<char*>(id3_tag.data()), std::streamsize(id3_tag.size()));
            if (!input) id3_tag.clear();
        }
        input.clear();
        input.seekg(start, std::ios::beg);
    }
    std::array<uint8_t, 4> signature{};
    input.read(reinterpret_cast<char*>(signature.data()), signature.size());
    if (!input || signature != std::array<uint8_t, 4>{'f', 'L', 'a', 'C'})
        throw std::runtime_error("input is not a native FLAC stream");

    Metadata metadata;
    bool last = false;
    while (!last) {
        std::array<uint8_t, 4> header{};
        input.read(reinterpret_cast<char*>(header.data()), header.size());
        if (!input) throw std::runtime_error("truncated FLAC metadata header");
        last = (header[0] & 0x80U) != 0;
        const uint8_t type = header[0] & 0x7fU;
        const uint32_t size = (uint32_t(header[1]) << 16U)
            | (uint32_t(header[2]) << 8U) | uint32_t(header[3]);
        std::vector<uint8_t> block(size);
        input.read(reinterpret_cast<char*>(block.data()), std::streamsize(block.size()));
        if (!input) throw std::runtime_error("truncated FLAC metadata block");

        if (type == 4) {
            const uint8_t* cursor = block.data();
            const uint8_t* end = cursor + block.size();
            const uint32_t vendor_size = read_le32(cursor, end);
            if (vendor_size > size_t(end - cursor)) throw std::runtime_error("invalid FLAC vendor length");
            cursor += vendor_size;
            const uint32_t count = read_le32(cursor, end);
            if (count > max_entries * 16U) throw std::runtime_error("too many FLAC comments");
            for (uint32_t index = 0; index < count; ++index) {
                const uint32_t comment_size = read_le32(cursor, end);
                if (comment_size > size_t(end - cursor)) throw std::runtime_error("invalid FLAC comment length");
                import_comment(metadata,
                    std::string(reinterpret_cast<const char*>(cursor), comment_size));
                cursor += comment_size;
            }
        } else if (type == 6) {
            try {
                CoverArt candidate = parse_flac_picture(block.data(), block.size());
                metadata.pictures.push_back(candidate);
                const bool preferred = candidate.picture_type == 3;
                if (!metadata.has_cover || (preferred && metadata.cover.picture_type != 3)) {
                    metadata.cover = std::move(candidate);
                    metadata.has_cover = true;
                }
            } catch (const std::exception&) {
                // A malformed optional picture must not discard valid audio/tags.
            }
        }
    }
    if (!id3_tag.empty()) {
        Metadata from_id3;
        read_id3v2(id3_tag.data(), id3_tag.size(), from_id3);
        if (metadata.tags.empty()) {
            metadata.text = std::move(from_id3.text);
            metadata.tags = std::move(from_id3.tags);
        }
        if (metadata.pictures.empty()) {
            metadata.pictures = std::move(from_id3.pictures);
            if (from_id3.has_cover) { metadata.cover = std::move(from_id3.cover); metadata.has_cover = true; }
        }
    }
    return metadata;
}

// ---------------------------------------------------------------- ID3v2
namespace {

std::string latin1_to_utf8(const uint8_t* p, size_t n) {
    std::string s;
    for (size_t i = 0; i < n; ++i) {
        const uint8_t c = p[i];
        if (c < 0x80) s += char(c);
        else { s += char(0xC0 | (c >> 6)); s += char(0x80 | (c & 0x3F)); }
    }
    return s;
}

void put_utf8(std::string& s, uint32_t cp) {
    if (cp < 0x80) s += char(cp);
    else if (cp < 0x800) { s += char(0xC0 | (cp >> 6)); s += char(0x80 | (cp & 0x3F)); }
    else if (cp < 0x10000) { s += char(0xE0 | (cp >> 12)); s += char(0x80 | ((cp >> 6) & 0x3F)); s += char(0x80 | (cp & 0x3F)); }
    else { s += char(0xF0 | (cp >> 18)); s += char(0x80 | ((cp >> 12) & 0x3F)); s += char(0x80 | ((cp >> 6) & 0x3F)); s += char(0x80 | (cp & 0x3F)); }
}

std::string utf16_to_utf8(const uint8_t* p, size_t n, bool big_endian) {
    if (n >= 2 && p[0] == 0xFF && p[1] == 0xFE) { big_endian = false; p += 2; n -= 2; }
    else if (n >= 2 && p[0] == 0xFE && p[1] == 0xFF) { big_endian = true; p += 2; n -= 2; }
    std::string s;
    for (size_t i = 0; i + 1 < n; i += 2) {
        uint32_t u = big_endian ? (uint32_t(p[i]) << 8 | p[i + 1]) : (uint32_t(p[i + 1]) << 8 | p[i]);
        if (u >= 0xD800 && u < 0xDC00 && i + 3 < n) {
            const uint32_t l = big_endian ? (uint32_t(p[i + 2]) << 8 | p[i + 3]) : (uint32_t(p[i + 3]) << 8 | p[i + 2]);
            if (l >= 0xDC00 && l < 0xE000) { u = 0x10000 + ((u - 0xD800) << 10) + (l - 0xDC00); i += 2; }
        }
        put_utf8(s, u);
    }
    return s;
}

// Length of one string of the given ID3 encoding at p (up to and without its terminator), and the terminator size.
size_t id3_strlen(const uint8_t* p, size_t n, uint8_t enc, size_t& term) {
    if (enc == 1 || enc == 2) {
        for (size_t i = 0; i + 1 < n; i += 2) if (p[i] == 0 && p[i + 1] == 0) { term = 2; return i; }
        term = 0; return n & ~size_t(1);
    }
    for (size_t i = 0; i < n; ++i) if (p[i] == 0) { term = 1; return i; }
    term = 0; return n;
}

std::string id3_text(const uint8_t* p, size_t n, uint8_t enc) {
    std::string s = enc == 0 ? latin1_to_utf8(p, n) : enc == 3 ? std::string(reinterpret_cast<const char*>(p), n)
                                                    : utf16_to_utf8(p, n, enc == 2);
    while (!s.empty() && (s.back() == '\0' || s.back() == ' ')) s.pop_back();
    return s;
}

// Text frames of ID3v2.3/2.4 (and the three-letter ids of v2.2) under Vorbis-comment keys
const char* id3_key(const std::string& id) {
    static const struct { const char* id; const char* key; } map[] = {
        {"TIT2", "TITLE"}, {"TT2", "TITLE"}, {"TPE1", "ARTIST"}, {"TP1", "ARTIST"}, {"TALB", "ALBUM"}, {"TAL", "ALBUM"},
        {"TPE2", "ALBUMARTIST"}, {"TP2", "ALBUMARTIST"}, {"TCON", "GENRE"}, {"TCO", "GENRE"}, {"TDRC", "DATE"},
        {"TYER", "DATE"}, {"TYE", "DATE"}, {"TRCK", "TRACKNUMBER"}, {"TRK", "TRACKNUMBER"}, {"TPOS", "DISCNUMBER"},
        {"TPA", "DISCNUMBER"}, {"TCOM", "COMPOSER"}, {"TCM", "COMPOSER"}, {"TCOP", "COPYRIGHT"}, {"TCR", "COPYRIGHT"},
        {"TSSE", "ENCODER"}, {"TSS", "ENCODER"}, {"TPUB", "LABEL"}, {"TPB", "PUBLISHER"}, {"TSRC", "ISRC"},
        {"TBPM", "BPM"}, {"TBP", "BPM"}, {"TKEY", "INITIALKEY"}, {"TLAN", "LANGUAGE"}, {"TEXT", "LYRICIST"},
        {"TPE3", "CONDUCTOR"}, {"TPE4", "REMIXER"}, {"TIT1", "GROUPING"}, {"TIT3", "SUBTITLE"}, {"TMOO", "MOOD"},
        {"TSOA", "ALBUMSORT"}, {"TSOP", "ARTISTSORT"}, {"TSOT", "TITLESORT"}, {"TSO2", "ALBUMARTISTSORT"},
        {"TDOR", "ORIGINALDATE"}, {"TORY", "ORIGINALDATE"}, {"TCMP", "COMPILATION"}, {"TENC", "ENCODEDBY"},
        {"TMED", "MEDIA"}, {"TOPE", "ORIGINALARTIST"}, {"TOAL", "ORIGINALALBUM"}};
    for (const auto& m : map) if (id == m.id) return m.key;
    return nullptr;
}

} // namespace

void read_id3v2(const uint8_t* d, size_t n, Metadata& metadata) {
    if (n < 10 || d[0] != 'I' || d[1] != 'D' || d[2] != '3') return;
    const unsigned ver = d[3];
    if (ver < 2 || ver > 4) return;
    const uint8_t flags = d[5];
    if ((d[6] | d[7] | d[8] | d[9]) & 0x80U) return;
    const size_t size = (size_t(d[6]) << 21) | (size_t(d[7]) << 14) | (size_t(d[8]) << 7) | size_t(d[9]);
    std::vector<uint8_t> body(d + 10, d + 10 + std::min(size, n - 10));
    auto unsync = [](std::vector<uint8_t>& b) {   // FF 00 -> FF
        size_t o = 0;
        for (size_t i = 0; i < b.size(); ++i) { b[o++] = b[i]; if (b[i] == 0xFF && i + 1 < b.size() && b[i + 1] == 0) ++i; }
        b.resize(o);
    };
    if ((flags & 0x80U) && ver < 4) unsync(body);
    size_t pos = 0;
    if ((flags & 0x40U) && ver >= 3) {   // extended header
        if (body.size() < 4) return;
        const size_t ext = ver == 4 ? ((size_t(body[0]) << 21) | (size_t(body[1]) << 14) | (size_t(body[2]) << 7) | body[3])
                                    : (((size_t(body[0]) << 24) | (size_t(body[1]) << 16) | (size_t(body[2]) << 8) | body[3]) + 4);
        pos = ext;
    }
    const size_t idlen = ver == 2 ? 3 : 4, hdr = ver == 2 ? 6 : 10;
    while (pos + hdr <= body.size()) {
        const std::string id(reinterpret_cast<const char*>(&body[pos]), idlen);
        if (id[0] == '\0') break;   // padding
        size_t fsize;
        if (ver == 2) fsize = (size_t(body[pos + 3]) << 16) | (size_t(body[pos + 4]) << 8) | body[pos + 5];
        else if (ver == 4) fsize = (size_t(body[pos + 4]) << 21) | (size_t(body[pos + 5]) << 14) | (size_t(body[pos + 6]) << 7) | body[pos + 7];
        else fsize = (size_t(body[pos + 4]) << 24) | (size_t(body[pos + 5]) << 16) | (size_t(body[pos + 6]) << 8) | body[pos + 7];
        const uint8_t fflags = ver == 2 ? 0 : body[pos + 9];
        pos += hdr;
        if (fsize > body.size() - pos) break;
        std::vector<uint8_t> f(body.begin() + std::ptrdiff_t(pos), body.begin() + std::ptrdiff_t(pos + fsize));
        pos += fsize;
        if (ver == 4) {
            if (fflags & 0x0CU) continue;               // compressed or encrypted: skipped
            if (fflags & 0x01U) { if (f.size() < 4) continue; f.erase(f.begin(), f.begin() + 4); }   // data length indicator
            if ((fflags & 0x02U) || (flags & 0x80U)) unsync(f);
        } else if (ver == 3 && (fflags & 0xC0U)) continue;   // compressed or encrypted
        if (f.empty()) continue;
        const uint8_t enc = f[0];
        try {
            if (id[0] == 'T' && id != "TXXX" && id != "TXX") {
                const char* key = id3_key(id);
                if (!key) continue;
                std::string v = id3_text(f.data() + 1, f.size() - 1, enc);
                // v2.4 separates several values with NUL: one tag each
                size_t a = 0;
                while (a <= v.size()) {
                    size_t b = v.find('\0', a); if (b == std::string::npos) b = v.size();
                    std::string one = v.substr(a, b - a);
                    const char* key = id3_key(id);   // per value: a track total below renames it
                    if (!one.empty()) {
                        if (std::string(key) == "GENRE" && one.size() > 2 && one[0] == '(' && one.find(')') != std::string::npos) {
                            const std::string rest = one.substr(one.find(')') + 1);
                            if (!rest.empty()) one = rest;
                        }
                        if (std::string(key) == "TRACKNUMBER" || std::string(key) == "DISCNUMBER") {
                            const size_t sl = one.find('/');
                            if (sl != std::string::npos) {   // the number first, then the total
                                import_tag(metadata, key, one.substr(0, sl));
                                one = one.substr(sl + 1);
                                key = std::string(key) == "TRACKNUMBER" ? "TRACKTOTAL" : "DISCTOTAL";
                            }
                        }
                        import_tag(metadata, key, one);
                    }
                    a = b + 1;
                }
            } else if (id == "TXXX" || id == "TXX") {
                size_t term = 0;
                const size_t dl = id3_strlen(f.data() + 1, f.size() - 1, enc, term);
                std::string name = id3_text(f.data() + 1, dl, enc);
                const size_t vo = 1 + dl + term;
                if (name.empty() || vo > f.size()) continue;
                std::string v = id3_text(f.data() + vo, f.size() - vo, enc);
                for (auto& ch : name) if (ch == '=') ch = '_';
                import_tag(metadata, name, v);
            } else if (id == "COMM" || id == "COM") {
                if (f.size() < 4) continue;
                size_t term = 0;
                const size_t dl = id3_strlen(f.data() + 4, f.size() - 4, enc, term);
                const std::string desc = id3_text(f.data() + 4, dl, enc);
                const size_t vo = 4 + dl + term;
                if (vo > f.size() || !desc.empty()) continue;   // only the plain comment (iTunes keeps data in described ones)
                import_tag(metadata, "COMMENT", id3_text(f.data() + vo, f.size() - vo, enc));
            } else if (id == "APIC" || id == "PIC") {
                CoverArt c;
                size_t o = 1;
                if (id == "PIC") {
                    if (f.size() < 5) continue;
                    const std::string fmt(reinterpret_cast<const char*>(&f[1]), 3);
                    c.mime_type = fmt == "PNG" ? "image/png" : "image/jpeg";
                    o = 4;
                } else {
                    const uint8_t* m = f.data() + 1;
                    size_t ml = 0;
                    while (1 + ml < f.size() && m[ml]) ++ml;
                    c.mime_type.assign(reinterpret_cast<const char*>(m), ml);
                    o = 1 + ml + 1;
                }
                if (o >= f.size()) continue;
                c.picture_type = f[o++];
                size_t term = 0;
                const size_t dl = id3_strlen(f.data() + o, f.size() - o, enc, term);
                c.description = id3_text(f.data() + o, dl, enc);
                o += dl + term;
                if (o >= f.size()) continue;
                c.data.assign(f.begin() + std::ptrdiff_t(o), f.end());
                metadata.pictures.push_back(c);
                if (!metadata.has_cover || (c.picture_type == 3 && metadata.cover.picture_type != 3)) {
                    metadata.cover = std::move(c);
                    metadata.has_cover = true;
                }
            }
        } catch (const std::exception&) {
            // a damaged frame costs that frame
        }
    }
}

} // namespace lxvoxel::metadata

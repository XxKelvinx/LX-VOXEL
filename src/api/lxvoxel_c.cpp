#include "lxvoxel/lxvoxel.h"
#include "decoder/decoder_core.hpp"
#include "lxvoxel/version.h"

#include <algorithm>
#include <cstring>
#include <exception>
#include <filesystem>
#include <memory>
#include <string>

struct lxvoxel_decoder {
    lxvoxel::DecodedAudio audio;
    uint64_t position = 0;
    std::string error;
};

extern "C" {

lxvoxel_decoder* lxvoxel_decoder_open_file(const char* path) {
    if (!path) return nullptr;
    std::unique_ptr<lxvoxel_decoder> d(new lxvoxel_decoder());
    try {
        lxvoxel::decode_file(
            std::filesystem::path(std::u8string(reinterpret_cast<const char8_t*>(path))),
            d->audio);
        return d.release();
    } catch (const std::exception& e) {
        return nullptr;
    } catch (...) {
        return nullptr;
    }
}

#if defined(_WIN32)
lxvoxel_decoder* lxvoxel_decoder_open_file_w(const wchar_t* path) {
    if (!path) return nullptr;
    std::unique_ptr<lxvoxel_decoder> d(new lxvoxel_decoder());
    try {
        lxvoxel::decode_file(std::filesystem::path(path), d->audio);
        return d.release();
    } catch (const std::exception&) {
        return nullptr;
    } catch (...) {
        return nullptr;
    }
}
#endif

void lxvoxel_decoder_close(lxvoxel_decoder* decoder) { delete decoder; }

int lxvoxel_decoder_get_info(const lxvoxel_decoder* d, lxvoxel_stream_info* info) {
    if (!d || !info) return -1;
    info->sample_rate = d->audio.sample_rate;
    info->channels = d->audio.channels;
    info->reserved = 0;
    info->samples_per_channel = d->audio.samples_per_channel;
    return 0;
}

const char* lxvoxel_decoder_get_metadata_text(
        const lxvoxel_decoder* d, lxvoxel_metadata_field field) {
    if (!d) return nullptr;
    const auto* value = d->audio.metadata.find(
        static_cast<lxvoxel::metadata::Field>(field));
    return value ? value->c_str() : nullptr;
}

int lxvoxel_decoder_get_cover_art(const lxvoxel_decoder* d, lxvoxel_cover_art* cover) {
    if (!d || !cover || !d->audio.metadata.has_cover) return -1;
    const auto& source = d->audio.metadata.cover;
    // JPEG XL only (a file from before v0.65 may carry a JPEG or PNG: not handed out; lxvoxel-mux converts it)
    if (!lxvoxel::container::is_jxl(source.data.data(), source.data.size())) return -1;
    cover->data = source.data.data();
    cover->size = source.data.size();
    cover->mime_type = source.mime_type.c_str();
    cover->description = source.description.c_str();
    cover->picture_type = source.picture_type;
    cover->width = source.width;
    cover->height = source.height;
    return 0;
}

uint32_t lxvoxel_decoder_get_average_bitrate(const lxvoxel_decoder* d) {
    return d ? d->audio.metadata.average_bitrate_bps : 0;
}

size_t lxvoxel_decoder_read_f32(lxvoxel_decoder* d, float* out, size_t frames) {
    if (!d || !out || frames == 0 || d->audio.channels == 0) return 0;
    const uint64_t remaining = d->audio.samples_per_channel > d->position
        ? d->audio.samples_per_channel - d->position : 0;
    const size_t n = size_t(std::min<uint64_t>(remaining, frames));
    const size_t ch = d->audio.channels;
    const size_t offset = size_t(d->position) * ch;
    std::memcpy(out, d->audio.pcm.data() + offset, n * ch * sizeof(float));
    d->position += n;
    return n;
}

int lxvoxel_decoder_seek(lxvoxel_decoder* d, uint64_t frame_index) {
    if (!d || frame_index > d->audio.samples_per_channel) return -1;
    d->position = frame_index;
    return 0;
}

const char* lxvoxel_decoder_last_error(const lxvoxel_decoder* d) {
    return d ? d->error.c_str() : "decoder is null";
}

const char* lxvoxel_version_string(void) { return LXVOXEL_VERSION_STRING; }

uint32_t lxvoxel_decoder_get_track_count(const lxvoxel_decoder* d) {
    if (!d) return 0;
    return d->audio.tracks.empty() ? 1u : uint32_t(d->audio.tracks.size());
}

int lxvoxel_decoder_get_track_info(const lxvoxel_decoder* d, uint32_t track, lxvoxel_track_info* info) {
    if (!d || !info || track >= lxvoxel_decoder_get_track_count(d)) return -1;
    if (d->audio.tracks.empty()) {
        info->start = 0; info->samples_per_channel = d->audio.samples_per_channel;
        info->cover_count = d->audio.metadata.has_cover ? 1u : 0u;
    } else {
        const auto& t = d->audio.tracks[track];
        info->start = t.start; info->samples_per_channel = t.samples; info->cover_count = uint32_t(t.covers.size());
    }
    info->reserved = 0;
    return 0;
}

const char* lxvoxel_decoder_get_track_text(const lxvoxel_decoder* d, uint32_t track, lxvoxel_metadata_field field) {
    if (!d || track >= lxvoxel_decoder_get_track_count(d)) return nullptr;
    const auto& m = d->audio.tracks.empty() ? d->audio.metadata : d->audio.tracks[track].metadata;
    const auto* value = m.find(static_cast<lxvoxel::metadata::Field>(field));
    return value ? value->c_str() : nullptr;
}

int lxvoxel_decoder_get_track_cover(const lxvoxel_decoder* d, uint32_t track, uint32_t index, lxvoxel_cover* cover) {
    if (!d || !cover || track >= lxvoxel_decoder_get_track_count(d)) return -1;
    std::memset(cover, 0, sizeof *cover);
    if (d->audio.tracks.empty()) {   // a file from before v0.65: the cover of its trailer
        const auto& m = d->audio.metadata;
        if (index != 0 || !m.has_cover || !lxvoxel::container::is_jxl(m.cover.data.data(), m.cover.data.size())) return -1;
        cover->data = m.cover.data.data(); cover->size = m.cover.data.size();
        cover->mime_type = m.cover.mime_type.c_str(); cover->description = m.cover.description.c_str();
        cover->picture_type = m.cover.picture_type; cover->width = m.cover.width; cover->height = m.cover.height;
        cover->mime_type = lxvoxel::container::COVER_MIME;
        return 0;
    }
    const auto& covers = d->audio.tracks[track].covers;
    if (index >= covers.size()) return -1;
    const auto& c = covers[index];
    cover->data = c.data.data(); cover->size = c.data.size();
    cover->mime_type = lxvoxel::container::COVER_MIME; cover->description = c.description.c_str();
    cover->picture_type = c.picture_type; cover->width = c.width; cover->height = c.height;
    cover->compression = c.compression;
    return 0;
}

const char* lxvoxel_decoder_get_stream_name(const lxvoxel_decoder* d) {
    return d ? d->audio.stream_name.c_str() : "";
}

} // extern "C"


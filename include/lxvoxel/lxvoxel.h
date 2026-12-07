#pragma once
#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) && defined(LXVOXEL_SHARED)
#  if defined(LXVOXEL_BUILDING_DLL)
#    define LXVOXEL_API __declspec(dllexport)
#  else
#    define LXVOXEL_API __declspec(dllimport)
#  endif
#else
#  define LXVOXEL_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct lxvoxel_decoder lxvoxel_decoder;

typedef struct lxvoxel_stream_info {
    uint32_t sample_rate;
    uint16_t channels;
    uint16_t reserved;
    uint64_t samples_per_channel;
} lxvoxel_stream_info;

typedef enum lxvoxel_metadata_field {
    LXVOXEL_METADATA_TITLE = 1,
    LXVOXEL_METADATA_ARTIST = 2,
    LXVOXEL_METADATA_ALBUM = 3,
    LXVOXEL_METADATA_ALBUM_ARTIST = 4,
    LXVOXEL_METADATA_GENRE = 5,
    LXVOXEL_METADATA_DATE = 6,
    LXVOXEL_METADATA_TRACK_NUMBER = 7,
    LXVOXEL_METADATA_TRACK_TOTAL = 8,
    LXVOXEL_METADATA_DISC_NUMBER = 9,
    LXVOXEL_METADATA_DISC_TOTAL = 10,
    LXVOXEL_METADATA_COMPOSER = 11,
    LXVOXEL_METADATA_COMMENT = 12,
    LXVOXEL_METADATA_COPYRIGHT = 13,
    LXVOXEL_METADATA_ENCODER = 14
} lxvoxel_metadata_field;

typedef struct lxvoxel_cover_art {
    const uint8_t* data;
    size_t size;
    const char* mime_type;
    const char* description;
    uint32_t picture_type;
    uint32_t width;
    uint32_t height;
} lxvoxel_cover_art;

/* Opens and decodes a .voxel file into an in-process pull decoder.
   v0.1.0 compatibility API: decoding is currently eager; callers can pull PCM
   in small chunks and never create an intermediate raw PCM file. */
LXVOXEL_API lxvoxel_decoder* lxvoxel_decoder_open_file(const char* path);
#if defined(_WIN32)
/* Wide-path variant for Windows hosts and packaged app services. */
LXVOXEL_API lxvoxel_decoder* lxvoxel_decoder_open_file_w(const wchar_t* path);
#endif
LXVOXEL_API void lxvoxel_decoder_close(lxvoxel_decoder* decoder);
LXVOXEL_API int lxvoxel_decoder_get_info(const lxvoxel_decoder* decoder, lxvoxel_stream_info* info);
/* Returned text and cover pointers remain valid until decoder_close. */
LXVOXEL_API const char* lxvoxel_decoder_get_metadata_text(
    const lxvoxel_decoder* decoder, lxvoxel_metadata_field field);
LXVOXEL_API int lxvoxel_decoder_get_cover_art(
    const lxvoxel_decoder* decoder, lxvoxel_cover_art* cover);
LXVOXEL_API uint32_t lxvoxel_decoder_get_average_bitrate(const lxvoxel_decoder* decoder);
LXVOXEL_API size_t lxvoxel_decoder_read_f32(lxvoxel_decoder* decoder, float* interleaved_pcm, size_t frames);
LXVOXEL_API int lxvoxel_decoder_seek(lxvoxel_decoder* decoder, uint64_t frame_index);
LXVOXEL_API const char* lxvoxel_decoder_last_error(const lxvoxel_decoder* decoder);

/* v0.65: tracks and covers of the .voxel container. The PCM of read_f32 is every track back to back without a gap;
   a track starts at lxvoxel_track_info.start. A file from before v0.65 is one track. Track numbers start at 0. */
typedef struct lxvoxel_track_info {
    uint64_t start;                 /* first frame of the track in the decoded PCM */
    uint64_t samples_per_channel;   /* exact length of the track */
    uint32_t cover_count;
    uint32_t reserved;
} lxvoxel_track_info;

/* Every cover of a v0.65 file is JPEG XL. JPEG and PNG appear only for the trailer cover of a file from before
   v0.65 (track 0, index 0). */
typedef enum lxvoxel_cover_format {
    LXVOXEL_COVER_JPEG = 1,
    LXVOXEL_COVER_PNG = 2,
    LXVOXEL_COVER_JXL = 4
} lxvoxel_cover_format;
typedef enum lxvoxel_cover_compression {
    LXVOXEL_COVER_UNKNOWN = 0,
    LXVOXEL_COVER_LOSSLESS = 1,
    LXVOXEL_COVER_LOSSY = 2
} lxvoxel_cover_compression;
typedef struct lxvoxel_cover {
    const uint8_t* data;
    size_t size;
    const char* mime_type;          /* image/jxl (image/jpeg or image/png only from files before v0.65) */
    const char* description;
    uint32_t picture_type;          /* as in ID3v2 / FLAC: 3 front cover, 4 back, 6 media, 0 other */
    uint32_t width;
    uint32_t height;
    uint32_t format;                /* lxvoxel_cover_format */
    uint32_t compression;           /* lxvoxel_cover_compression; a recompressed JPEG counts as lossless */
    uint32_t reserved;
} lxvoxel_cover;

LXVOXEL_API uint32_t lxvoxel_decoder_get_track_count(const lxvoxel_decoder* decoder);
LXVOXEL_API int lxvoxel_decoder_get_track_info(const lxvoxel_decoder* decoder, uint32_t track, lxvoxel_track_info* info);
LXVOXEL_API const char* lxvoxel_decoder_get_track_text(
    const lxvoxel_decoder* decoder, uint32_t track, lxvoxel_metadata_field field);
LXVOXEL_API int lxvoxel_decoder_get_track_cover(
    const lxvoxel_decoder* decoder, uint32_t track, uint32_t index, lxvoxel_cover* cover);
/* Album or playlist name of the container; "" if none. */
LXVOXEL_API const char* lxvoxel_decoder_get_stream_name(const lxvoxel_decoder* decoder);
LXVOXEL_API const char* lxvoxel_version_string(void);

#ifdef __cplusplus
}
#endif


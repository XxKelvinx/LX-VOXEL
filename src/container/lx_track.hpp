// LX-VOXEL tracks in the .voxel container: conversion from the old file layout (v0.64 and earlier: header,
// superframes, metadata trailer), the LX stream of a track, metadata in both directions, and a running decoder that
// turns the packets of a track into PCM while they arrive (gapless streaming).
#pragma once
#include "container/container.hpp"
#include "metadata/metadata.hpp"

#include <atomic>
#include <condition_variable>
#include <deque>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <vector>

namespace lxvoxel::container {

// Superframes of an LX stream (header excluded), split by their compact headers without decoding.
bool split_superframes(const uint8_t* stream, size_t bytes, uint32_t frame_count, std::vector<std::vector<uint8_t>>& out, std::string& err);

// Tags and the metadata of the LX library
void tags_from_metadata(const metadata::Metadata& m, std::vector<Tag>& tags);
void metadata_from_track(const Track& t, metadata::Metadata& m);   // text, first cover, INF, PS

// One track from an LX header, its superframes and metadata (tags, cover, INF, PS).
Track make_track(const uint8_t* header, size_t header_bytes, std::vector<std::vector<uint8_t>> frames, const metadata::Metadata& m);

// Covers the encoder stores instead of the one in the metadata (--cover, --cover-as, --no-cover). Unset: the cover
// of the metadata as it is.
std::optional<std::vector<Cover>>& encoder_covers();

// A .voxel of either layout as a container. The old layout becomes one track.
bool load_any(const uint8_t* p, size_t n, File& out, std::string& err);

// Header + superframes of a track: what decode_stream() reads.
std::vector<uint8_t> lx_stream(const Track& t);

// Running decoder of one track. push() the superframes in order, then finish(). ready() grows while decoding;
// pcm() holds ready() final samples per channel (interleaved stereo float32, 48 kHz). The LX decoder has process-wide
// state, so one track decodes at a time per process; a second Decoder waits until the first one is done.
class Decoder {
public:
    Decoder();
    ~Decoder();
    Decoder(const Decoder&) = delete;
    Decoder& operator=(const Decoder&) = delete;
    bool start(const TrackInfo& info, std::string& err);
    void push(std::vector<uint8_t> superframe);
    void finish();
    void abort();
    uint64_t ready() const { return ready_.load(std::memory_order_acquire); }
    uint64_t samples() const { return samples_; }
    bool done() const { return done_.load(std::memory_order_acquire); }
    bool failed() const { return failed_.load(std::memory_order_acquire); }
    std::string error() const;
    const float* pcm() const { return pcm_.load(std::memory_order_acquire); }
    uint64_t wait_ready(uint64_t n, int ms) const;   // until ready() >= n, the end of the decode, or ms
private:
    struct Buf;
    struct Impl;
    void run();
    mutable std::mutex mu_;
    mutable std::condition_variable cv_;
    std::deque<std::vector<uint8_t>> queue_;
    bool fin_ = false, abort_ = false;
    std::vector<uint8_t> header_, ext_inf_, ext_ps_;
    uint64_t samples_ = 0;
    std::atomic<uint64_t> ready_{0};
    std::atomic<bool> done_{false}, failed_{false};
    std::atomic<const float*> pcm_{nullptr};
    std::string error_;
    std::thread th_;
    std::unique_ptr<Impl> impl_;
};

} // namespace lxvoxel::container

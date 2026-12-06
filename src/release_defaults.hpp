#pragma once
#include <cstdlib>
#include <cstring>
// Rate profile (v0.41, encoder decisions only; decoder and syntax are rate independent).
// Ported from the unified-v2 research line:
//   all rates : FEAR KKT without the r>=0 clamp, per-band utility normalisation
//               (EQ 19, alpha -0.35), no 256 blocks, transient scale 1.0,
//               no direct-coding escape above 16.59 kHz
//   <=112     : KKT floor -2 oct, IS ratio 4, SFC off
//   <=144     : KKT floor 0,      IS ratio 1
//   >144      : KKT floor 0,      IS ratio 0
// The 112/144 switch points are the geometric midpoints of the measured rates
// 96/128/160; they were not measured themselves.
namespace lxvoxel_profile {
inline float& kbps() noexcept { static float k=0.f; return k; }
// Low-rate mode (v0.57, switch point 32 kbit/s since v0.58): mono core (header flag 0x0800, M = (L+R)/2, no S channel) from 16 kbit/s, plus
// parametric stereo (trailer entry 0x201, src/ext/ps.hpp) from ps_min_kbps(). The encoder refuses rates below min_kbps().
// At and above mono_max_kbps() the stereo core is used, unless --mono / --ps / --hybrid is given or the input is mono.
// From hybrid_min_kbps() wide songs get the hybrid instead of mono + PS (see hybrid() below).
inline float min_kbps() noexcept { return 16.f; }
inline float mono_max_kbps() noexcept {
    return 32.f; }   // user decision 2026-12-05: below 32 the stage matters less than artefacts, PS has more reserve.
                     // Earlier measurement put the switch at 26 (dev, 24 songs): mono + PS ahead of the stereo core at 24 in
                     // Zimtohrli (+0.11 MOS, LXP -4.2), behind at 28 in both (-0.15 / -6.9) and at 32 / 40 clearly
inline float ps_min_kbps() noexcept {
    return 16.f; }   // user decision 2026-12-05: 16..31 kbit/s is always mono core + parametric stereo
// Lowest rate at which --stereo may be chosen; below it the encoder codes mono + PS (default, --ps) or --mono.
inline float stereo_min_kbps() noexcept { return 25.f; }
// Stereo mode: 0 = automatic by rate, 1 = mono core without stereo parameters (--mono, or a mono input),
// 2 = mono core + parametric stereo (--ps), 3 = stereo core (--stereo).
// Stereo mode chosen on the command line: 0 = automatic by rate, 1 = --mono (mono core, no stereo parameters),
// 2 = --ps (mono core + parametric stereo), 3 = --stereo (always the stereo core), 4 = --hybrid.
inline int& stereo_mode() noexcept { static int m=0; return m; }
// Hybrid (v0.59): the stereo core codes the side signal only below 2.1 kHz, parametric stereo takes over above
// (PS from band hybrid_ps_band() of 20; the decoder passes the decoded L/R below it). Default from stereo_min_kbps()
// to below mono_max_kbps(). Six songs at 28 kbit/s against the stereo core: LXP Raum -2.8, Sauberheit +3.1,
// MOS -0.03; against mono + PS: LXP +2.6, MOS +0.12. Mono + PS stays the default below hybrid_min_kbps().
inline int hybrid_ps_band() noexcept { return 10; }   // bin 45 = 2109 Hz
// The encoder chooses between mono + PS and the hybrid by rate and stereo width W = 10 log10(E_S / E_M) of the song
// (set by main.cpp after reading the input). Hold set, 40 songs, MOS advantage of the hybrid grows with W
// (correlation +0.6..+0.7): at 21 kbit/s PS wins 39 of 40 songs, at 28 the hybrid wins 37 of 40. Threshold from the
// hold sweep: hybrid if W >= -8 dB at 22, -11 at 24, -14 from 26 kbit/s (linear in between). Hold, against PS only:
// 22 kbit/s MOS -0.004 LXP +0.44, 24 kbit/s MOS +0.027 LXP +1.70, 28 kbit/s MOS +0.152 LXP +3.34.
// Below hybrid_min_kbps() always PS; --hybrid is allowed from hybrid_allowed_kbps().
inline float hybrid_min_kbps() noexcept { return 22.f; }
inline float hybrid_allowed_kbps() noexcept { return 20.f; }
inline float& width_db() noexcept { static float w=0.f; return w; }
// v0.60: tonality of the whole file (lx_ps::tonality_db, set by main.cpp). Very tonal files (synthetic tones, solo
// instruments) get the long transition with half-overlap 512 instead of 256: the short overlap lets the quantisation
// noise of sustained partials pulse at the block rate, audible as a slight modulation below 1 kHz (plucked tones at
// 160 kbit/s). Music measured 5.3..16.3 dB (hold, dev, whole songs) and keeps 256; the tonal items that gain lie at
// 19..37 dB (plucked +7.7 LXP at 160, saw lead +9.7); saw bass (17.1 dB) loses MOS at 48 with 512 and stays below.
inline float& tonality_db() noexcept { static float t=0.f; return t; }
inline float tonal_overlap_db() noexcept { return 18.f; }
inline bool tonal_overlap() noexcept { return tonality_db()>=tonal_overlap_db(); }
inline float hybrid_width_db(float k) noexcept { return k>=26.f? -14.f : -8.f-1.5f*(k-22.f); }
inline bool hybrid() noexcept {
    if(stereo_mode()==4) return true;
    if(stereo_mode()!=0) return false;
    return kbps()>=hybrid_min_kbps() && kbps()<mono_max_kbps() && width_db()>=hybrid_width_db(kbps()); }
inline bool mono() noexcept {
    if(stereo_mode()==1 || stereo_mode()==2) return true;
    if(stereo_mode()==3 || stereo_mode()==4) return false;
    return kbps()>0.f && kbps()<mono_max_kbps() && !hybrid(); }
inline bool ps() noexcept {
    if(stereo_mode()==2) return true;
    if(stereo_mode()!=0) return false;
    return mono() && kbps()>=ps_min_kbps(); }
// Low-rate profile (v0.44, measured at 32/48 kbps on the 10-item main set + 20-item holdout):
// FEAR-TCQ RD mode 6, no utility EQ tilt, TCQ lambda 0, transient threshold x3, LF tilt 1,
// plus the EFX energy-fill extension (src/ext/efx.hpp) whose side info is budgeted from the
// nominal rate (core rate = nominal - efx_budget).
inline float lowrate_max() noexcept {
    return 80.f; }   // measured: low profile beats the old profile at 64/72/80 (LXP, main+holdout)
inline bool lowrate() noexcept { return kbps()>0.f && kbps()<=lowrate_max(); }
// EFX is gated by its own rate limit (research: LX_EFX_MAXRATE), independent of the low-rate knob profile.
inline float efx_max_kbps() noexcept {
    return 1.0e9f; }   // v0.45: at every rate (measured 48..256 against Opus with LXP and Zimtohrli, 24 songs)
inline bool efx_rate() noexcept { return kbps()>0.f && kbps()<=efx_max_kbps(); }
// EFX geometry (v0.45, measured at the exact file rate):
//   <=40 kbps  3-band groups, 2 dB steps (unchanged from v0.44, not measured again)
//   41..88     1 dB steps, range +-9 dB; 2-band groups up to 72 kbps, 1-band above; noise in the holes above
//              4.5 kHz (<=56), 5 kHz (<=72), 8 kHz (<=88), shaped by a temporal envelope of 4 slots per block
//   >88        1 dB steps, range +-6 dB, gain correction only (no noise in the holes): 1-band groups up to 244 kbps,
//              2-band above
inline float efx_q() noexcept { const float r=kbps(); return r<=40.f?2.0f:(r<=144.f?1.0f:0.5f); }   // v0.48: 0.5 dB above 144 kbps
inline int efx_bands() noexcept { const float r=kbps(); return r<=40.f?3:(r<=72.f?2:1); }
inline float efx_max_db() noexcept { return (kbps()>40.f && kbps()<=88.f)?9.f:6.f; }   // range of the correction
inline float efx_fillmin() noexcept { const float r=kbps(); return r<=40.f?3000.f:(r<=56.f?4500.f:(r<=72.f?5000.f:(r<=88.f?8000.f:30000.f))); }
// v0.51: upper end of the blind extension above the coded range (20 kHz), 0 = off. Costs no bits: two header bytes.
inline float efx_top_hz() noexcept { return 21000.f; }
// v0.51: floor fill above 88 kbps (below, the EFX noise fill already closes the holes): coefficients from 9.5 kHz that
// decoded to zero get pseudo-noise of 1/16 band step, i.e. 13 dB below the quantisation noise of a coded coefficient
// (1/8 step cost 0.3 LXP on music and 2 on clicks over a tone; 1/16 is neutral). Not next to digital silence in time,
// see the decoder. No bits. Level in 1/64 step, lower limit in Hz.
inline int efx_floor_level64() noexcept { return kbps()>88.f?4:0; }
inline float efx_floor_fmin_hz() noexcept { return 9500.f; }
inline bool efx_floor_long_only() noexcept { return false; }
// v0.63, INF (Intelligent Noise Fill, the noise system called EFX in the code), time part: the fill noise follows
// the temporal envelope of the original in 4 slots per block at every rate up to 88 kbps (was 41..88). Costs
// 0.3..0.5 kbps. Hold 10 against v0.62 together with the stereo part (LXP / Zimtohrli MOS): 16 kbps +3.3 / +0.39,
// 20 +1.1 / +0.16, 24 +1.2 / +0.07, 32 +0.1 / +0.03, 48 +0.2 / 0; 8 slots are worse at every rate.
inline int efx_tslots() noexcept { return kbps()<=88.f?4:0; }
// TNS (v0.47), 41..244 kbps: two regions, 4.9..9.4 kHz (bands 33..39) and 9.4 kHz upwards (bands 40..47), order 2,
// 4-bit reflection coefficients, one filter per channel allowed, lag window on. Costs about 0.2 kbps. Measured
// 48..256 against Opus: better in LXP and Zimtohrli up to 192, no change at 256; larger filters, more regions or a
// lower start frequency gained nothing. lo = first ERB band (>= 48: off), split = first bands of further regions.
// v0.50: no filter in frames whose high-pass envelope repeats within the block (per: threshold of
// lx_envelope_periodicity). Several pulses of a low tone in one block are not one event; a filter of order 2 then
// shapes the block wrongly. The guard holds only while nothing new sets in (frame novelty of the block decision
// below per_nov): a hit inside a periodic passage keeps its filter (one song lost 0.07 MOS without this).
// Saw bass 48 kbps +4.8 LXP / +0.41 Zimtohrli MOS, cello +1.2 / +0.04, music unchanged.
inline void tns_config(int& lo,int& order,int& res,int& nsplit,int* split,int& v2,int& lagwin,double& coef_bits,double& per,double& per_nov) noexcept {
    const float r=kbps(); const bool on=r>40.f;   // v0.48: no upper limit
    lo=on?33:99; order=2; res=4; nsplit=on?1:0; split[0]=on?40:0; split[1]=split[2]=0; v2=on?2:0; lagwin=1; coef_bits=4.0; per=on?0.6:0.0; per_nov=2.0; }
// First guess of the extension rate; the exact-rate loop of the encoder corrects the core target afterwards.
inline float efx_budget_kbps() noexcept {
    static const float pt[][2]={{32.f,3.0f},{48.f,5.7f},{64.f,5.1f},{72.f,4.8f},{80.f,10.5f},{88.f,9.5f},{96.f,8.4f},{128.f,5.5f},{144.f,4.6f},{152.f,6.5f},{192.f,4.5f},{256.f,3.0f},{320.f,2.0f},{480.f,1.0f}};
    const float r=kbps(); const int n=int(sizeof(pt)/sizeof(pt[0]));
    if(r<=pt[0][0]) return pt[0][1];
    for(int i=1;i<n;++i) if(r<=pt[i][0]) return pt[i-1][1]+(pt[i][1]-pt[i-1][1])*(r-pt[i-1][0])/(pt[i][0]-pt[i-1][0]);
    return pt[n-1][1]; }
inline const char* value(const char* n) noexcept {
    const float r=kbps();
    if(!(r>0.f)) return nullptr;                       // fixed-BPC research mode: no profile
    if(r<=lowrate_max()){
        if(!std::strcmp(n,"LX_EQ_ALPHA")) return r>40.f?"-0.3":"0";
        if(!std::strcmp(n,"LX_FEAR_TCQ")) return "6";
        // v0.45 (41..88 kbps): with the gain correction of EFX in place a rate price in the trellis pays again
        // (lambda 0.5, no mid-band price factor, plain RD mode), and the low-frequency tilt is halved and starts
        // at 250 Hz. Measured at 48/64/80 against Opus with LXP and Zimtohrli.
        if(!std::strcmp(n,"LX_FBR_RD_MODE")) return r>40.f?"0":"11";
        if(!std::strcmp(n,"LXR_TCQL")) return r>40.f?"0.5":"0";
        if(r>40.f && !std::strcmp(n,"LXR_TCQL_LR")) return "0";   // v0.46: no rate price in L/R frames (uncorrelated stereo: +4.8 LXP at 48 kbps)
        if(!std::strcmp(n,"LX_TD_THRESHOLD_SCALE")) return r>40.f?"1":"3";   // v0.45: 1 measured better at 48/64/80 in both metrics
        if(!std::strcmp(n,"LX_LF_TILT")) return r>40.f?"0.5":"1";
        if(r>40.f && !std::strcmp(n,"LX_LF_F0")) return "250";
        if(r>40.f){   // measured +0.2 (48) .. +0.8 (80) LXP; -1.0 at 32
            if(!std::strcmp(n,"LX_EQ_ALPHA")) return "-0.3";
            if(!std::strcmp(n,"LX_FEAR_FUSION_SCALE")) return "0";
        }
    }
    // v0.45 stereo: L/R only on clear evidence (measured better at 48..192, neutral on uncorrelated and panned
    // material); no per-band rotation of M/S frames at low rates (its side information does not pay there).
    if(!std::strcmp(n,"LX_STEREO_BIAS")) return "0.5";
    if(!std::strcmp(n,"LX_SGC_ENABLE")) return r<=88.f?"0":"1";
    // v0.46: 512-sample sine transition (half-overlap 256) between stationary 1024-blocks, standard 128 elsewhere.
    // Measured 48..256: better in both metrics up to 192 kbps, slightly worse in LXP at 256. Full 1024 overlap
    // was measured worse in LXP at 48..96.
    if(!std::strcmp(n,"LX_OVL")) return "256";   // v0.48: at every rate (better against ULX-VOXEL at 256..480 too)
    // v0.49 block decision: an attack counts only as far as its loudest two cells (2 x 128 samples) rise above the
    // loudest two cells of the preceding 1024 samples; fully from +50 %, not at all below +10 %. Low pitched,
    // overtone-rich tones (brass, bowed strings, voice, saw bass) are pulse trains whose energy jumps from cell to
    // cell; they were coded almost entirely in 512-blocks. The long overlap is also used where the cells differ but
    // the loudest pair matches within 3 dB on both sides of the block boundary. Measured 32..256 kbps.
    if(!std::strcmp(n,"LX_NOV_LO")) return "1.1";
    if(!std::strcmp(n,"LX_NOV_HI")) return "1.5";
    if(!std::strcmp(n,"LX_OVL_PAIR")) return "3";
    // v0.48 high rates, measured against ULX-VOXEL at 256 / 320 / 480 kbps and against Opus at 128..256:
    //   > 144 kbps  the bands above 16.6 kHz are coded directly instead of being replaced by noise
    //   > 244 kbps  no rate price in the trellis, utility exponent +0.3, more weight for 16.6..20 kHz
    if(!std::strcmp(n,"LX_LOW_RATE_CUTOFF")) return r>144.f?"0":"1";
    if(r>244.f){
        if(!std::strcmp(n,"LX_HI_TILT")) return r>400.f?"2.8":"1.4";
        if(!std::strcmp(n,"LX_HI_LO")) return "16600";
        if(!std::strcmp(n,"LX_HI_HI")) return "20100";
    }
    // v0.53: masking over time. (1) Forward masking (encode_core_part1.inl): what the excitation carried over from the
    // frames before (time constants of ITU-R BS.1387) exceeds the present one by is added to the threshold, at most
    // a factor of 4 - detail right after a hit is coded more coarsely, not dropped. (2) Temporal equalisation
    // (encode_core_part2.inl): passages whose forecast entropy per sample is below 0.9 of the track mean (a sparse,
    // quiet intro) get finer steps, all the way to that level (k = 1), at most one octave, mean over +-12 frames.
    // (1) pays for (2): measured on whole songs the starts gain and the rest does not lose.
    if(!std::strcmp(n,"LX_FM_TAU")) return "1";
    if(!std::strcmp(n,"LX_FM_CAP")) return "4";
    if(!std::strcmp(n,"LX_TEQ_K")) return "1";
    if(!std::strcmp(n,"LX_TEQ_THETA")) return "0.9";
    if(!std::strcmp(n,"LX_TEQ_MAX")) return "1";
    if(!std::strcmp(n,"LX_TEQ_SPAN")) return "12";
    if(!std::strcmp(n,"LX_KKT_NOCLAMP")) return "1";
    if(!std::strcmp(n,"LX_KKT_FLOOR")) return r<=112.f?"2":"0";
    // v0.61: no intensity stereo at any rate (was: ratio 4 up to 112, 1 up to 144 kbps). Measured 24..144 kbps on hold 40
    // and 96/112 on dev 24: better or equal in Zimtohrli everywhere (32 kbps +0.069 MOS, 48 +0.016, 112 +0.006), LXP
    // better from 32 kbps on except hold 96 (-0.14). IS lost up to 8 dB of energy above 11 kHz on dense stereo highs.
    if(!std::strcmp(n,"LX_IS_QRATIO")) return "0";
    if(!std::strcmp(n,"LX_SFC_DISABLE")) return r<=112.f?"1":"0";
    if(!std::strcmp(n,"LX_EQ_MODE")) return "19";
    if(!std::strcmp(n,"LX_EQ_ALPHA")) return r<=244.f?"0":"0.3";   // v0.45: 0 measured better at 96..192 once the gain correction is on
    if(!std::strcmp(n,"LX_FEAR_TCQ")) return r==80.f?"6":"0";
    if(!std::strcmp(n,"LX_FBR_RD_MODE")) return r==80.f?"11":"0";
    if(!std::strcmp(n,"LXR_TCQL")) return r>244.f?"0":"1"; // 80 kbps only: measured low-rate RD profile
    if(!std::strcmp(n,"LX_DISABLE_256")) return "1";
    if(!std::strcmp(n,"LX_TD_THRESHOLD_SCALE")) return "1.0";
    if(!std::strcmp(n,"LX_HF_ESCAPE_MODE")) return "0";
    return nullptr;
}
}
// The encoder reads its rate profile only from this table; no environment variable overrides it.
inline const char* lxvoxel_release_env(const char* n) noexcept { return lxvoxel_profile::value(n); }

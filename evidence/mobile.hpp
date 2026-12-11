#pragma once
#include "model/config.hpp"
#include "thermal/integrate.hpp"
#include <filesystem>
#include <string>
#include <vector>

namespace thermal {

// A named grid-cell anchor of one moving recorder route.
struct MobileAnchor {
    std::string probe;
    std::string name;
    std::size_t x = 0;
    std::size_t y = 0;
};

// Engineering exposure parameters carried by the mobile record itself.
struct MobileMeter {
    std::string probe;
    double threshold = 0;
    double limit = 0;
};

// One team's registration of the box-change instant.
struct TeamMove {
    std::string probe;
    std::string team;
    double time = 0;
};

struct MobileRoute {
    std::string probe;
    std::string before;  // anchor used before the move
    std::string after;   // anchor used after the move
};

enum class LocatorKind { at_cell, side_anchor, among_anchors };

struct MobileSample {
    std::string probe;
    std::string id;
    double time = 0;
    double observed = 0;
    double tolerance = 0;
    LocatorKind kind = LocatorKind::at_cell;
    std::size_t x = 0;
    std::size_t y = 0;
    std::string anchor_a;  // side_anchor: the anchor; among_anchors: first
    std::string anchor_b;  // among_anchors: second
};

struct MobileRecord {
    std::vector<MobileAnchor> anchors;
    std::vector<MobileMeter> meters;
    std::vector<TeamMove> teams;
    std::vector<MobileRoute> routes;
    std::vector<MobileSample> samples;
};

// Post-hoc localization supplement (LOCATIONS 1).
struct LocationFix {
    std::string probe;
    std::string sample;
    std::size_t x = 0;
    std::size_t y = 0;
};

struct LocationMove {
    std::string probe;
    double time = 0;
};

struct LocationResolution {
    std::vector<LocationMove> moves;
    std::vector<LocationFix> fixes;
    const LocationFix* find_fix(const std::string& probe, const std::string& id) const;
    const LocationMove* find_move(const std::string& probe) const;
};

enum class MobileVerdict { confirmed, deviation, uncertain };

const char* verdict_token(MobileVerdict verdict);

// One admissible (position, time) interpretation of a reading.
struct Hypothesis {
    std::string label;
    std::size_t cell = 0;
    double time = 0;
    double predicted = 0;
    double difference = 0;  // predicted - observed
};

struct MobileRowResult {
    MobileSample sample;
    MobileVerdict verdict = MobileVerdict::uncertain;
    std::string basis;
    std::vector<Hypothesis> hypotheses;
    std::vector<std::string> reasons;
};

struct TrackSegmentReport {
    std::string probe;
    std::string anchor;
    std::string material;
    double from = 0;
    double to = 0;
    double start_temperature = 0;
    double end_temperature = 0;
    Exposure exposure;
};

struct TrackReport {
    std::string probe;
    double threshold = 0;
    double limit = 0;
    std::vector<TrackSegmentReport> segments;
    Exposure combined;
};

struct MobileComparison {
    std::vector<MobileRowResult> rows;
    std::vector<TrackReport> tracks;
    std::size_t confirmed = 0;
    std::size_t deviation = 0;
    std::size_t uncertain = 0;
    std::string disposition;  // complete | held | deviation | deviation-held
};

MobileRecord read_mobile(const std::filesystem::path& path);
LocationResolution read_locations(const std::filesystem::path& path, const MobileRecord& record);

MobileComparison compare_mobile(const Config& config, const Run& run,
    const MobileRecord& record, const LocationResolution* locations);

// Deterministic audit body (also the stdout report).
std::string mobile_body(const Config& config, const Run& run, const MobileRecord& record,
    const LocationResolution* locations, const MobileComparison& comparison,
    const std::string& record_bytes, const std::string* location_bytes);

// Envelope-wrapped verdict artifact and its byte-exact re-verification.
std::string render_mobile_verdict(const Config& config, const Run& run,
    const MobileRecord& record, const LocationResolution* locations,
    const MobileComparison& comparison, const std::string& record_bytes,
    const std::string* location_bytes);
void verify_mobile_verdict(const std::filesystem::path& path, const Config& config,
    const Run& run, const MobileRecord& record, const LocationResolution* locations,
    const std::string& record_bytes, const std::string* location_bytes);
}

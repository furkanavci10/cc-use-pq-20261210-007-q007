#include "evidence/mobile.hpp"
#include "continuity/files.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace thermal {
namespace {
constexpr std::size_t mobile_byte_limit = 512 * 1024;
constexpr std::size_t location_byte_limit = 64 * 1024;
constexpr std::size_t max_samples = 4096;
constexpr std::size_t max_anchors = 256;
constexpr std::size_t max_teams = 512;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

bool finite_between(double value, double lo, double hi) {
    return std::isfinite(value) && value >= lo && value <= hi;
}

bool identifier(const std::string& name) {
    return !name.empty() && name.size() <= 32 &&
        std::all_of(name.begin(), name.end(), [](unsigned char c) {
            return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                (c >= '0' && c <= '9') || c == '-' || c == '_';
        });
}

std::size_t parse_cell_index(const std::string& text) {
    std::size_t value = 0;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size()) {
        throw std::runtime_error("expected a non-negative grid coordinate: " + text);
    }
    return value;
}

std::string number(double value) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
    return out.str();
}

double epsilon_for(double value) {
    return 1e-10 * std::max(1.0, std::abs(value));
}

const MobileAnchor* find_anchor(const MobileRecord& record, const std::string& probe,
    const std::string& name) {
    for (const auto& anchor : record.anchors) {
        if (anchor.probe == probe && anchor.name == name) return &anchor;
    }
    return nullptr;
}

const MobileRoute* find_route(const MobileRecord& record, const std::string& probe) {
    for (const auto& route : record.routes) {
        if (route.probe == probe) return &route;
    }
    return nullptr;
}

const MobileMeter* find_meter(const MobileRecord& record, const std::string& probe) {
    for (const auto& meter : record.meters) {
        if (meter.probe == probe) return &meter;
    }
    return nullptr;
}

std::vector<std::size_t> material_layout(const Config& config) {
    std::vector<std::size_t> cells(config.nx * config.ny);
    for (const auto& block : config.blocks) {
        for (std::size_t y = block.y0; y < block.y1; ++y) {
            for (std::size_t x = block.x0; x < block.x1; ++x) {
                cells[config.cell(x, y)] = block.material;
            }
        }
    }
    return cells;
}

Exposure merge_track(const TrackReport& report) {
    if (report.segments.empty()) throw std::runtime_error("empty track");
    Exposure total = report.segments.front().exposure;
    for (std::size_t i = 1; i < report.segments.size(); ++i) {
        const auto& previous = report.segments[i - 1];
        const auto& current = report.segments[i];
        total.above += current.exposure.above;
        total.excess += current.exposure.excess;
        total.maximum = std::max(total.maximum, current.exposure.maximum);
        total.minimum = std::min(total.minimum, current.exposure.minimum);
        const bool contiguous = previous.exposure.active &&
            previous.end_temperature > report.threshold &&
            current.start_temperature > report.threshold;
        total.episodes += current.exposure.episodes - (contiguous ? 1U : 0U);
        if (total.first_onset < 0) total.first_onset = current.exposure.first_onset;
        if (current.exposure.last_above_end >= 0) {
            total.last_above_end = current.exposure.last_above_end;
        }
        total.active = current.exposure.active;
    }
    return total;
}
}  // namespace

const char* verdict_token(MobileVerdict verdict) {
    switch (verdict) {
    case MobileVerdict::confirmed: return "confirmed";
    case MobileVerdict::deviation: return "deviation";
    case MobileVerdict::uncertain: return "uncertain";
    }
    return "unknown";
}

const LocationFix* LocationResolution::find_fix(const std::string& probe,
    const std::string& id) const {
    for (const auto& fix : fixes) {
        if (fix.probe == probe && fix.sample == id) return &fix;
    }
    return nullptr;
}

const LocationMove* LocationResolution::find_move(const std::string& probe) const {
    for (const auto& move : moves) {
        if (move.probe == probe) return &move;
    }
    return nullptr;
}

MobileRecord read_mobile(const std::filesystem::path& path) {
    const auto bytes = read_file(path, mobile_byte_limit);
    std::istringstream lines(bytes);
    lines.imbue(std::locale::classic());
    std::string line;
    MobileRecord record;
    bool heading = false;
    std::size_t line_number = 0;
    std::set<std::pair<std::string, std::string>> sample_ids;
    std::set<std::pair<std::string, std::string>> anchor_names;
    while (std::getline(lines, line)) {
        ++line_number;
        if (line.size() > 2048) throw std::runtime_error("mobile record line too long: " +
                                                          std::to_string(line_number));
        if (const auto pos = line.find('#'); pos != std::string::npos) line.resize(pos);
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        std::string tag;
        if (!(row >> tag)) continue;
        if (!heading) {
            std::string version;
            if (tag != "MOBILE" || !(row >> version) || version != "1") {
                throw std::runtime_error("expected MOBILE 1");
            }
            std::string extra;
            if (row >> extra) throw std::runtime_error("unexpected MOBILE header field");
            heading = true;
            continue;
        }
        std::string extra;
        try {
            if (tag == "anchor") {
                require(record.anchors.size() < max_anchors, "too many anchors");
                MobileAnchor anchor;
                std::string x, y;
                if (!(row >> anchor.probe >> anchor.name >> x >> y) || (row >> extra)) {
                    throw std::runtime_error("malformed anchor row");
                }
                require(identifier(anchor.probe) && identifier(anchor.name),
                    "invalid anchor name");
                anchor.x = parse_cell_index(x);
                anchor.y = parse_cell_index(y);
                require(anchor_names.emplace(anchor.probe, anchor.name).second,
                    "duplicate anchor");
                record.anchors.push_back(std::move(anchor));
            } else if (tag == "meter") {
                MobileMeter meter;
                if (!(row >> meter.probe >> meter.threshold >> meter.limit) || (row >> extra) ||
                    !identifier(meter.probe) || !finite_between(meter.threshold, -200, 1000) ||
                    !finite_between(meter.limit, 0, 1e16)) {
                    throw std::runtime_error("malformed meter row");
                }
                require(find_meter(record, meter.probe) == nullptr, "duplicate meter");
                record.meters.push_back(meter);
            } else if (tag == "team") {
                require(record.teams.size() < max_teams, "too many team registrations");
                TeamMove move;
                if (!(row >> move.probe >> move.team >> move.time) || (row >> extra)) {
                    throw std::runtime_error("malformed team row");
                }
                require(identifier(move.probe) && identifier(move.team) &&
                    finite_between(move.time, 0, 1e7), "invalid team registration");
                record.teams.push_back(move);
            } else if (tag == "route") {
                MobileRoute route;
                if (!(row >> route.probe >> route.before >> route.after) || (row >> extra) ||
                    !identifier(route.probe) || !identifier(route.before) ||
                    !identifier(route.after) || route.before == route.after) {
                    throw std::runtime_error("malformed route row");
                }
                require(find_route(record, route.probe) == nullptr, "duplicate route");
                record.routes.push_back(route);
            } else if (tag == "sample") {
                require(record.samples.size() < max_samples, "too many mobile samples");
                MobileSample sample;
                std::string locator;
                if (!(row >> sample.probe >> sample.id >> sample.time >> sample.observed >>
                        sample.tolerance >> locator)) {
                    throw std::runtime_error("malformed sample row");
                }
                require(identifier(sample.probe) && identifier(sample.id),
                    "invalid sample identity");
                require(finite_between(sample.time, 0, 1e7) &&
                        finite_between(sample.observed, -200, 1000) &&
                        finite_between(sample.tolerance, 0, 1000),
                    "invalid sample numeric field");
                if (locator == "at") {
                    std::string x, y;
                    if (!(row >> x >> y) || (row >> extra)) {
                        throw std::runtime_error("malformed at locator");
                    }
                    sample.kind = LocatorKind::at_cell;
                    sample.x = parse_cell_index(x);
                    sample.y = parse_cell_index(y);
                } else if (locator == "side") {
                    if (!(row >> sample.anchor_a) || (row >> extra) ||
                        !identifier(sample.anchor_a)) {
                        throw std::runtime_error("malformed side locator");
                    }
                    sample.kind = LocatorKind::side_anchor;
                } else if (locator == "among") {
                    if (!(row >> sample.anchor_a >> sample.anchor_b) || (row >> extra) ||
                        !identifier(sample.anchor_a) || !identifier(sample.anchor_b) ||
                        sample.anchor_a == sample.anchor_b) {
                        throw std::runtime_error("malformed among locator");
                    }
                    sample.kind = LocatorKind::among_anchors;
                } else {
                    throw std::runtime_error("unknown location locator: " + locator);
                }
                require(sample_ids.emplace(sample.probe, sample.id).second,
                    "duplicate sample identity");
                record.samples.push_back(std::move(sample));
            } else {
                throw std::runtime_error("unknown mobile record tag: " + tag);
            }
        } catch (const std::exception& error) {
            throw std::runtime_error("mobile record line " + std::to_string(line_number) +
                                     ": " + error.what());
        }
    }
    if (!heading || record.samples.empty()) {
        throw std::runtime_error("mobile record has no samples");
    }
    return record;
}

LocationResolution read_locations(const std::filesystem::path& path,
    const MobileRecord& record) {
    const auto bytes = read_file(path, location_byte_limit);
    std::istringstream lines(bytes);
    lines.imbue(std::locale::classic());
    std::string line;
    LocationResolution resolution;
    bool heading = false;
    std::size_t line_number = 0;
    std::set<std::pair<std::string, std::string>> fixed_samples;
    std::unordered_set<std::string> moved_probes;
    while (std::getline(lines, line)) {
        ++line_number;
        if (line.size() > 2048) throw std::runtime_error("locations line too long");
        if (const auto pos = line.find('#'); pos != std::string::npos) line.resize(pos);
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        std::string tag;
        if (!(row >> tag)) continue;
        if (!heading) {
            std::string version;
            if (tag != "LOCATIONS" || !(row >> version) || version != "1") {
                throw std::runtime_error("expected LOCATIONS 1");
            }
            std::string extra;
            if (row >> extra) throw std::runtime_error("unexpected LOCATIONS header field");
            heading = true;
            continue;
        }
        std::string extra;
        try {
            if (tag == "move") {
                LocationMove move;
                if (!(row >> move.probe >> move.time) || (row >> extra) ||
                    !identifier(move.probe) || !finite_between(move.time, 0, 1e7)) {
                    throw std::runtime_error("malformed location move row");
                }
                require(moved_probes.insert(move.probe).second, "duplicate location move");
                resolution.moves.push_back(move);
            } else if (tag == "locate") {
                LocationFix fix;
                std::string at, x, y;
                if (!(row >> fix.probe >> fix.sample >> at >> x >> y) || (row >> extra) ||
                    at != "at") {
                    throw std::runtime_error("malformed locate row");
                }
                fix.x = parse_cell_index(x);
                fix.y = parse_cell_index(y);
                bool known = false;
                for (const auto& sample : record.samples) {
                    if (sample.probe == fix.probe && sample.id == fix.sample) known = true;
                }
                require(known, "location fix references unknown sample");
                require(fixed_samples.emplace(fix.probe, fix.sample).second,
                    "duplicate location fix");
                resolution.fixes.push_back(fix);
            } else {
                throw std::runtime_error("unknown locations tag: " + tag);
            }
        } catch (const std::exception& error) {
            throw std::runtime_error("locations line " + std::to_string(line_number) +
                                     ": " + error.what());
        }
    }
    if (!heading) throw std::runtime_error("locations file missing LOCATIONS 1 heading");
    return resolution;
}

namespace {
struct Candidate {
    std::string label;
    std::size_t cell;
    std::string basis;
};

struct PlannedRow {
    MobileRowResult result;
    std::vector<std::size_t> request_ids;  // index into the flat request vector
};

void validate_record_against_config(const Config& config, const MobileRecord& record,
    const LocationResolution* locations) {
    for (const auto& anchor : record.anchors) {
        if (anchor.x >= config.nx || anchor.y >= config.ny) {
            throw std::runtime_error("mobile anchor outside grid: " + anchor.probe + "/" +
                                     anchor.name);
        }
    }
    for (const auto& route : record.routes) {
        if (!find_anchor(record, route.probe, route.before) ||
            !find_anchor(record, route.probe, route.after)) {
            throw std::runtime_error("route references an undeclared anchor: " + route.probe);
        }
    }
    for (const auto& sample : record.samples) {
        if (sample.kind == LocatorKind::side_anchor &&
            !find_anchor(record, sample.probe, sample.anchor_a)) {
            throw std::runtime_error("sample references undeclared anchor: " + sample.id);
        }
        if (sample.kind == LocatorKind::among_anchors &&
            (!find_anchor(record, sample.probe, sample.anchor_a) ||
             !find_anchor(record, sample.probe, sample.anchor_b))) {
            throw std::runtime_error("sample references undeclared anchors: " + sample.id);
        }
        if ((sample.kind == LocatorKind::at_cell &&
             (sample.x >= config.nx || sample.y >= config.ny))) {
            throw std::runtime_error("sample cell outside grid: " + sample.id);
        }
    }
    if (locations) {
        for (const auto& fix : locations->fixes) {
            if (fix.x >= config.nx || fix.y >= config.ny) {
                throw std::runtime_error("location fix outside grid: " + fix.sample);
            }
        }
        for (const auto& move : locations->moves) {
            if (!find_route(record, move.probe)) {
                throw std::runtime_error("confirmed move requires a route for probe: " +
                                         move.probe);
            }
        }
    }
}

std::vector<TeamMove> team_times(const MobileRecord& record, const std::string& probe) {
    std::vector<TeamMove> result;
    for (const auto& team : record.teams) {
        if (team.probe == probe) result.push_back(team);
    }
    std::sort(result.begin(), result.end(), [](const TeamMove& a, const TeamMove& b) {
        return a.time < b.time;
    });
    return result;
}

std::vector<std::string> dispute_reasons(const Config& config,
    const std::vector<TeamMove>& teams, double lo, double hi) {
    std::vector<std::string> reasons;
    reasons.push_back("MOVE_TIME_DISPUTE");
    for (const auto& team : teams) {
        reasons.push_back("team-" + team.team + "=" + number(team.time));
    }
    reasons.push_back("interval=" + number(lo) + ".." + number(hi));
    for (const auto& stage : config.stages) {
        if (stage.end > lo - epsilon_for(lo) && stage.end < hi + epsilon_for(hi)) {
            reasons.push_back("stage-boundary=" + number(stage.end) +
                              " stage-name=" + stage.name);
        }
    }
    return reasons;
}
}  // namespace

MobileComparison compare_mobile(const Config& config, const Run& run,
    const MobileRecord& record, const LocationResolution* locations) {
    Integrator(config).validate_run(run);
    validate_record_against_config(config, record, locations);
    MobileComparison comparison;
    comparison.rows.reserve(record.samples.size());

    std::vector<SampleRequest> requests;
    std::vector<PlannedRow> planned_rows;
    requests.reserve(record.samples.size() * 2);

    for (const auto& sample : record.samples) {
        MobileRowResult row;
        row.sample = sample;
        std::vector<Candidate> candidates;
        const LocationFix* fix = locations ? locations->find_fix(sample.probe, sample.id)
                                            : nullptr;
        const LocationMove* move = locations ? locations->find_move(sample.probe) : nullptr;
        const MobileRoute* route = find_route(record, sample.probe);

        auto add_candidate = [&](const std::string& label, std::size_t cell,
                                 const std::string& basis) {
            candidates.push_back({label, cell, basis});
        };

        if (fix) {
            const auto cell = config.cell(fix->x, fix->y);
            add_candidate("location-fix@(" + std::to_string(fix->x) + "," +
                              std::to_string(fix->y) + ")",
                cell, "location:fix");
            row.basis = "location:fix";
        } else if (sample.kind == LocatorKind::at_cell) {
            add_candidate("record-at@(" + std::to_string(sample.x) + "," +
                              std::to_string(sample.y) + ")",
                config.cell(sample.x, sample.y), "record:at");
            row.basis = "record:at";
        } else if (sample.kind == LocatorKind::side_anchor) {
            const auto* anchor = find_anchor(record, sample.probe, sample.anchor_a);
            add_candidate("side:" + anchor->name + "@(" + std::to_string(anchor->x) + "," +
                              std::to_string(anchor->y) + ")",
                config.cell(anchor->x, anchor->y), "record:side");
            row.basis = "record:side";
        } else {
            const auto* first = find_anchor(record, sample.probe, sample.anchor_a);
            const auto* second = find_anchor(record, sample.probe, sample.anchor_b);
            const auto teams = team_times(record, sample.probe);
            bool resolved = false;
            if (move && route) {
                const auto* before = find_anchor(record, sample.probe, route->before);
                const auto* after = find_anchor(record, sample.probe, route->after);
                const bool before_side = sample.time < move->time;
                const auto* chosen = before_side ? before : after;
                add_candidate("location-move:" + chosen->name + "@(" +
                                  std::to_string(chosen->x) + "," + std::to_string(chosen->y) + ")",
                    config.cell(chosen->x, chosen->y), "location:move");
                row.basis = "location:move";
                resolved = true;
            } else if (!teams.empty() && route) {
                const double lo = teams.front().time;
                const double hi = teams.back().time;
                const auto* before = find_anchor(record, sample.probe, route->before);
                const auto* after = find_anchor(record, sample.probe, route->after);
                if (sample.time <= lo + epsilon_for(lo) && sample.time < hi) {
                    add_candidate("team-envelope:" + before->name + "@(" +
                                       std::to_string(before->x) + "," +
                                       std::to_string(before->y) + ")",
                        config.cell(before->x, before->y), "team-envelope:before");
                    row.basis = "team-envelope:before";
                    resolved = true;
                } else if (sample.time >= hi - epsilon_for(hi) && sample.time > lo) {
                    add_candidate("team-envelope:" + after->name + "@(" +
                                      std::to_string(after->x) + "," +
                                      std::to_string(after->y) + ")",
                        config.cell(after->x, after->y), "team-envelope:after");
                    row.basis = "team-envelope:after";
                    resolved = true;
                } else {
                    row.reasons = dispute_reasons(config, teams, lo, hi);
                }
            }
            if (!resolved) {
                add_candidate("among:" + first->name + "@(" + std::to_string(first->x) +
                                  "," + std::to_string(first->y) + ")",
                    config.cell(first->x, first->y), "record:among");
                add_candidate("among:" + second->name + "@(" + std::to_string(second->x) +
                                  "," + std::to_string(second->y) + ")",
                    config.cell(second->x, second->y), "record:among");
                row.basis = "record:among";
                if (row.reasons.empty()) {
                    row.reasons.push_back("POSITION_AMBIGUOUS");
                    row.reasons.push_back("candidates=" + sample.anchor_a + "|" +
                                          sample.anchor_b);
                }
            }
        }

        PlannedRow planned_row;
        planned_row.result = std::move(row);
        for (const auto& candidate : candidates) {
            Hypothesis hypothesis;
            hypothesis.label = candidate.label;
            hypothesis.cell = candidate.cell;
            hypothesis.time = sample.time;
            const std::size_t request_id = requests.size();
            requests.push_back({sample.time, candidate.cell});
            planned_row.request_ids.push_back(request_id);
            planned_row.result.hypotheses.push_back(std::move(hypothesis));
        }
        planned_rows.push_back(std::move(planned_row));
    }

    const auto predicted = Integrator(config).sample_points(run.completed, requests);

    for (auto& planned_row : planned_rows) {
        auto& result = planned_row.result;
        for (std::size_t j = 0; j < result.hypotheses.size(); ++j) {
            auto& hypothesis = result.hypotheses[j];
            hypothesis.predicted = predicted[planned_row.request_ids[j]];
            hypothesis.difference = hypothesis.predicted - result.sample.observed;
        }
        if (result.hypotheses.size() == 1) {
            const double difference = result.hypotheses.front().difference;
            if (std::abs(difference) <= result.sample.tolerance) {
                result.verdict = MobileVerdict::confirmed;
                result.reasons.push_back("MATCH residual=" + number(difference) +
                                         " bound=" + number(result.sample.tolerance));
                ++comparison.confirmed;
            } else {
                result.verdict = MobileVerdict::deviation;
                result.reasons.push_back("MEASUREMENT_DEVIATION residual=" + number(difference) +
                                         " bound=" + number(result.sample.tolerance));
                ++comparison.deviation;
            }
        } else {
            result.verdict = MobileVerdict::uncertain;
            if (result.reasons.empty()) result.reasons.push_back("POSITION_AMBIGUOUS");
            for (const auto& hypothesis : result.hypotheses) {
                result.reasons.push_back("candidate-residual " + hypothesis.label +
                                         " predicted=" + number(hypothesis.predicted) +
                                         " difference=" + number(hypothesis.difference));
            }
            ++comparison.uncertain;
        }
        comparison.rows.push_back(std::move(result));
    }

    // Resolved trajectories (authoritative move instant from localization)
    // preserve one exposure ledger per recorder across material legs.
    const auto materials = material_layout(config);
    std::unordered_set<std::string> tracked;
    if (locations) {
        for (const auto& meter : record.meters) {
            const auto* move = locations->find_move(meter.probe);
            const auto* route = find_route(record, meter.probe);
            if (!move || !route || !tracked.insert(meter.probe).second) continue;
            const double horizon = config.stages[run.completed - 1].end;
            if (move->time < 0 || move->time > horizon + epsilon_for(horizon)) {
                throw std::runtime_error("confirmed move outside completed prefix: " +
                                         meter.probe);
            }
            const auto* before = find_anchor(record, meter.probe, route->before);
            const auto* after = find_anchor(record, meter.probe, route->after);
            std::vector<TrajectoryLeg> legs;
            std::vector<std::string> leg_anchors;
            if (move->time > 0) {
                legs.push_back({0.0, move->time, config.cell(before->x, before->y)});
                leg_anchors.push_back(route->before);
            }
            if (horizon > move->time) {
                legs.push_back({move->time, horizon, config.cell(after->x, after->y)});
                leg_anchors.push_back(route->after);
            }
            auto traces = Integrator(config).trace_legs(run.completed, legs, meter.threshold);
            TrackReport report;
            report.probe = meter.probe;
            report.threshold = meter.threshold;
            report.limit = meter.limit;
            for (std::size_t k = 0; k < traces.size(); ++k) {
                TrackSegmentReport segment;
                segment.probe = meter.probe;
                segment.anchor = leg_anchors[k];
                segment.material = config.materials[materials[legs[k].cell]].name;
                segment.from = traces[k].leg.from;
                segment.to = traces[k].leg.to;
                segment.start_temperature = traces[k].start_temperature;
                segment.end_temperature = traces[k].end_temperature;
                segment.exposure = traces[k].evidence;
                report.segments.push_back(std::move(segment));
            }
            report.combined = merge_track(report);
            comparison.tracks.push_back(std::move(report));
        }
    }

    if (comparison.deviation > 0) {
        comparison.disposition = comparison.uncertain > 0 ? "deviation-held" : "deviation";
    } else if (comparison.uncertain > 0) {
        comparison.disposition = "held";
    } else {
        comparison.disposition = "complete";
    }
    return comparison;
}

std::string mobile_body(const Config& config, const Run& run, const MobileRecord& record,
    const LocationResolution* locations, const MobileComparison& comparison,
    const std::string& record_bytes, const std::string* location_bytes) {
    (void)record;
    (void)locations;  // classification is fully reflected in comparison.rows
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    out << "mobile-record " << hex_fingerprint(fingerprint(record_bytes)) << '\n';
    if (location_bytes) {
        out << "locations " << hex_fingerprint(fingerprint(*location_bytes)) << '\n';
    } else {
        out << "locations none\n";
    }
    out << "progress " << run.completed << ' ' << config.stages.size() << ' ' << run.steps << '\n';
    out << "summary " << comparison.rows.size() << ' ' << comparison.confirmed << ' '
        << comparison.deviation << ' ' << comparison.uncertain << ' '
        << comparison.disposition << '\n';
    for (const auto& row : comparison.rows) {
        out << "row " << row.sample.probe << ' ' << row.sample.id << ' ' << row.sample.time
            << ' ' << row.sample.observed << ' ' << row.sample.tolerance << ' '
            << verdict_token(row.verdict) << ' ' << row.basis << '\n';
        for (const auto& hypothesis : row.hypotheses) {
            const double abs_difference = std::abs(hypothesis.difference);
            out << "check " << row.sample.probe << ' ' << row.sample.id << ' '
                << hypothesis.label << ' ' << hypothesis.time << ' ' << hypothesis.predicted
                << ' ' << hypothesis.difference << ' ' << abs_difference << ' '
                << row.sample.tolerance << ' '
                << (abs_difference <= row.sample.tolerance ? 1 : 0) << '\n';
        }
        for (const auto& reason : row.reasons) {
            out << "reason " << row.sample.probe << ' ' << row.sample.id << ' ' << reason << '\n';
        }
    }
    for (const auto& track : comparison.tracks) {
        for (const auto& segment : track.segments) {
            const auto& e = segment.exposure;
            out << "track " << track.probe << ' ' << segment.anchor << ' ' << segment.material
                << ' ' << segment.from << ' ' << segment.to << ' ' << e.minimum << ' '
                << e.maximum << ' ' << e.above << ' ' << e.excess << ' ' << e.first_onset << ' '
                << e.last_above_end << ' ' << e.episodes << ' ' << (e.active ? 1 : 0) << ' '
                << segment.start_temperature << ' ' << segment.end_temperature << '\n';
        }
        const auto& e = track.combined;
        out << "track-total " << track.probe << ' ' << track.threshold << ' ' << track.limit
            << ' ' << e.minimum << ' ' << e.maximum << ' ' << e.above << ' ' << e.excess << ' '
            << e.first_onset << ' ' << e.last_above_end << ' ' << e.episodes << ' '
            << (e.active ? 1 : 0) << '\n';
    }
    return out.str();
}

std::string render_mobile_verdict(const Config& config, const Run& run,
    const MobileRecord& record, const LocationResolution* locations,
    const MobileComparison& comparison, const std::string& record_bytes,
    const std::string* location_bytes) {
    const auto body = mobile_body(config, run, record, locations, comparison, record_bytes,
        location_bytes);
    return envelope("MOBILEVERDICT", body);
}

void verify_mobile_verdict(const std::filesystem::path& path, const Config& config,
    const Run& run, const MobileRecord& record, const LocationResolution* locations,
    const std::string& record_bytes, const std::string* location_bytes) {
    const auto saved = read_file(path, 8 * 1024 * 1024);
    open_envelope(saved, "MOBILEVERDICT");
    const auto comparison = compare_mobile(config, run, record, locations);
    const auto expected = render_mobile_verdict(config, run, record, locations, comparison,
        record_bytes, location_bytes);
    if (saved != expected) {
        throw std::runtime_error("mobile verdict differs from deterministic recomputation");
    }
}
}  // namespace thermal

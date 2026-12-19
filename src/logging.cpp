#include "amici/logging.h"
#include "amici/misc.h"

#include <cstdarg>

namespace amici {

void Logger::log(
    LogSeverity severity, std::string const& identifier,
    std::string const& message
) {
    log_limited(severity, identifier, {}, message);
}

void Logger::log(
    LogSeverity const severity, std::string const& identifier,
    char const* format, ...
) {
    va_list argptr;
    va_start(argptr, format);
    auto const message = printf_to_string(format, argptr);
    va_end(argptr);

    log(severity, identifier, message);
}

void Logger::log_with_subject(
    LogSeverity const severity, std::string const& identifier,
    std::string const& subject, char const* format, ...
) {
    va_list argptr;
    va_start(argptr, format);
    auto const message = printf_to_string(format, argptr);
    va_end(argptr);

    log_limited(severity, identifier, subject, message);
}

void Logger::upsert_item(
    std::size_t& index, LogSeverity const severity,
    std::string const& identifier, std::string const& message
) {
    // `items` is public and may have been modified
    if (index < items.size() && items[index].identifier == identifier
        && items[index].severity == severity) {
        items[index].message = message;
        return;
    }
    index = items.size();
    items.emplace_back(severity, identifier, message);
}

void Logger::log_limited(
    LogSeverity const severity, std::string const& identifier,
    std::string const& subject, std::string const& message
) {
    if (severity == LogSeverity::error) {
        items.emplace_back(severity, identifier, message);
        return;
    }

    auto const severity_index = static_cast<std::size_t>(severity);
    auto& num_limited_items = num_limited_items_.at(severity_index);
    auto const limit_reached = num_limited_items >= max_limited_messages;
    auto key = std::make_tuple(severity, identifier, subject);
    auto it = repeats_.find(key);
    if (it == repeats_.end() && !limit_reached) {
        it = repeats_.emplace(std::move(key), RepeatState{}).first;
    }

    if (it != repeats_.end()) {
        auto& state = it->second;
        ++state.count;
        if (state.count <= max_repeated_messages && !limit_reached) {
            items.emplace_back(severity, identifier, message);
            ++num_limited_items;
            return;
        }
        if (state.count > max_repeated_messages
            && (state.summary_index != no_item || !limit_reached)) {
            auto const is_new = state.summary_index == no_item;
            upsert_item(
                state.summary_index, severity, identifier,
                std::to_string(state.count - max_repeated_messages)
                    + " similar message(s) suppressed. Last one: " + message
            );
            if (is_new)
                ++num_limited_items;
            return;
        }
    }

    // over the limit for this severity
    auto& over_limit = over_limit_.at(severity_index);
    ++over_limit.count;
    upsert_item(
        over_limit.summary_index, severity, limit_reached_identifier,
        std::to_string(over_limit.count)
            + " further message(s) suppressed after reaching the limit of "
            + std::to_string(max_limited_messages)
            + " messages of this severity. Last one: [" + identifier + "] "
            + message
    );
}

} // namespace amici

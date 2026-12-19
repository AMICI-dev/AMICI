#ifndef AMICI_LOGGER_H
#define AMICI_LOGGER_H

#include <array>
#include <cstddef>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace amici {

struct LogItem;

/**
 * @brief Severity levels for logging.
 */
enum class LogSeverity {
    error,
    warning,
    debug,
};

/**
 * @brief A logger, holding a list of error messages.
 *
 * Repeated messages are limited: per severity, identifier and subject, only
 * the first `max_repeated_messages` messages are stored. Further ones are
 * summarized in a single item, which counts them and holds the last one. This
 * item stays at the position of the first suppressed message. Per severity, at
 * most `max_limited_messages` items are stored; further messages are
 * summarized in one additional item. Errors are always stored.
 */
class Logger {
  public:
    /** Maximum number of stored messages per severity, identifier and
     * subject */
    static constexpr int max_repeated_messages = 10;

    /** Maximum number of stored non-error items per severity, including
     * summaries, but excluding the one reporting messages beyond this limit */
    static constexpr int max_limited_messages = 1000;

    /** Identifier of the item summarizing messages beyond
     * `max_limited_messages` */
    static constexpr char const* limit_reached_identifier
        = "AMICI:LOG_LIMIT_REACHED";

    Logger() = default;
    /**
     * @brief Add a log entry
     *
     * @param severity Severity level
     * @param identifier Short identifier for the logged event
     * @param message A more detailed message
     */
    void
    log(LogSeverity severity, std::string const& identifier,
        std::string const& message);

    /**
     * @brief Add a log entry about a specific subject, with printf-like
     * message formatting.
     *
     * Repeated messages are limited per identifier and subject, so that
     * messages about one subject don't hide those about another.
     *
     * @param severity Severity level
     * @param identifier Short identifier for the logged event
     * @param subject What the message is about, e.g., `xdot[0]`
     * @param format printf format string
     * @param ... arguments to be formatted
     */
    void log_with_subject(
        LogSeverity severity, std::string const& identifier,
        std::string const& subject, char const* format, ...
    );

#if SWIG_VERSION >= 0x040002
    /**
     * @brief Add a log entry with printf-like message formatting
     * @param severity Severity level
     * @param identifier Short identifier for the logged event
     * @param format printf format string
     * @param ... arguments to be formatted
     */
#else
    // swig 4.0.1 segfaults on "@param ..."
    // see https://github.com/swig/swig/issues/1643
    /**
     * @brief Add a log entry with printf-like message formatting
     *
     * @param severity Severity level
     * @param identifier Short identifier for the logged event
     * @param format printf format string
     */
#endif
    void
    log(LogSeverity severity, std::string const& identifier, char const* format,
        ...);

    /** The log items. Must not be modified while logging. */
    std::vector<LogItem> items;

  private:
    /**
     * @brief Add a log entry, limiting repeated messages.
     *
     * @param severity Severity level
     * @param identifier Short identifier for the logged event
     * @param subject What the message is about, or empty
     * @param message A more detailed message
     */
    void log_limited(
        LogSeverity severity, std::string const& identifier,
        std::string const& subject, std::string const& message
    );

    /**
     * @brief Append an item or, if `index` refers to an item with this
     * severity and identifier, update its message.
     *
     * @param index Index of the item to update, set to the index of the
     * appended item otherwise
     * @param severity Severity level
     * @param identifier Short identifier for the logged event
     * @param message A more detailed message
     */
    void upsert_item(
        std::size_t& index, LogSeverity severity, std::string const& identifier,
        std::string const& message
    );

    /** Index value for "no item" */
    static constexpr std::size_t no_item = static_cast<std::size_t>(-1);

    /** Number of messages and index of the summary item, per key */
    struct RepeatState {
        /** Number of messages logged for this key */
        long long count = 0;
        /** Index of the summary item in `items`, or `no_item` */
        std::size_t summary_index = no_item;
    };

    /** State per (severity, identifier, subject) */
    std::map<std::tuple<LogSeverity, std::string, std::string>, RepeatState>
        repeats_;

    /** Number of stored items per severity, including summaries */
    std::array<int, 3> num_limited_items_{};

    /** Messages suppressed due to `max_limited_messages`, per severity, and
     * the index of the item summarizing them */
    std::array<RepeatState, 3> over_limit_{};
};

/**
 * @brief A log item.
 */
struct LogItem {
    /**
     * @brief Default ctor.
     */
    LogItem() = default;

    /**
     * @brief Construct a LogItem
     *
     * @param severity
     * @param identifier
     * @param message
     */
    LogItem(
        LogSeverity const severity, std::string const& identifier,
        std::string const& message
    )
        : severity(severity)
        , identifier(identifier)
        , message(message) {}

    /** Severity level */
    LogSeverity severity = LogSeverity::error;

    /** Short identifier for the logged event */
    std::string identifier;

    /** A more detailed and readable message */
    std::string message;
};

} // namespace amici
#endif // AMICI_LOGGER_H

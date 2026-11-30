#ifndef AMICI_EVENT_H
#define AMICI_EVENT_H

#include "amici/defines.h"
#include "amici/model_state.h"

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <list>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace amici {

/**
 * @brief Index of a root function that defines the event time of a
 * discontinuity.
 *
 * The last root that changed from negative to positive, or, if there is
 * none, the last root that crossed zero. If several roots crossed zero,
 * their event times may differ (see `Discontinuity::tau_root_of`).
 *
 * @param roots_found Root crossing directions (1, -1, or 0)
 * @return Root index, or -1 if no root crossed zero
 */
inline int event_time_root(std::vector<int> const& roots_found) {
    int ie_tau = -1;
    for (std::size_t ie = 0; ie < roots_found.size(); ++ie) {
        if (roots_found[ie] == 1)
            ie_tau = static_cast<int>(ie);
    }
    if (ie_tau >= 0)
        return ie_tau;
    for (std::size_t ie = 0; ie < roots_found.size(); ++ie) {
        if (roots_found[ie] != 0)
            ie_tau = static_cast<int>(ie);
    }
    return ie_tau;
}

/**
 * @brief Vectors for some of the root functions, e.g., for those that crossed
 * zero in a discontinuity.
 *
 * Usually, only few of possibly many root functions are involved. The
 * vectors are stored as pairs of the root index and the vector, in the order
 * they were added.
 */
class RootVectors {
  public:
    /** Root index and vector */
    using value_type = std::pair<int, std::vector<realtype>>;

    /**
     * @brief Vector of a root function.
     *
     * @param ie Root index
     * @return Pointer to the vector, or `nullptr` if there is none
     */
    [[nodiscard]] std::vector<realtype> const* find(int const ie) const {
        auto const it = std::ranges::find(entries_, ie, &value_type::first);
        return it == entries_.end() ? nullptr : &it->second;
    }

    /**
     * @brief Vector of a root function, added if there is none.
     *
     * Invalidates references to the other vectors if one is added.
     *
     * @param ie Root index
     * @param n Size of the vector, if added
     * @return The vector, initialized with zeros if added
     */
    std::vector<realtype>& get_or_add(int const ie, std::size_t const n) {
        auto const it = std::ranges::find(entries_, ie, &value_type::first);
        if (it != entries_.end())
            return it->second;
        return entries_.emplace_back(ie, std::vector<realtype>(n, 0.0)).second;
    }

    /** @brief Remove all vectors. */
    void clear() noexcept { entries_.clear(); }

    /**
     * @brief Whether there are no vectors.
     * @return `true` if empty
     */
    [[nodiscard]] bool empty() const noexcept { return entries_.empty(); }

    /**
     * @brief Iterator to the first pair of root index and vector.
     * @return Iterator
     */
    [[nodiscard]] auto begin() const noexcept { return entries_.begin(); }

    /**
     * @brief Iterator past the last pair of root index and vector.
     * @return Iterator
     */
    [[nodiscard]] auto end() const noexcept { return entries_.end(); }

  private:
    std::vector<value_type> entries_;
};

/**
 * @brief The Event class
 *
 * Represents an event. I.e., a potential discontinuity in the state or state
 * derivative that occurs when some trigger function transitions from `false` to
 * `true`.
 *
 * This will be extended to represent trigger time, trigger persistence,
 * event assignment priority, and other properties of the respective event
 * trigger and event assignments.
 */

class Event {
  public:
    /**
     * @brief Event constructor
     *
     * @param id ID of the event
     * @param use_values_from_trigger_time Whether the event assignment is
     * evaluated using the state from the time point at which the event
     * triggered (true), or at the time point at which the event assignment
     * is evaluated (False).
     * @param initial_value Initial value of the root function
     * @param priority Priority of the event assignments
     */
    Event(
        std::string id, bool use_values_from_trigger_time, bool initial_value,
        realtype priority
    )
        : id_(id)
        , use_values_from_trigger_time_(use_values_from_trigger_time)
        , initial_value_(initial_value)
        , priority_(priority) {}

    /**
     * @brief Get the ID of the event
     *
     * @return The ID of the event.
     */
    std::string const& get_id() const { return id_; }

    /**
     * @brief Get the initial value of the root function
     *
     * @return The value of the root function at t_0.
     */
    bool get_initial_value() const { return initial_value_; }

    /**
     * @brief Get the priority of the event assignments
     *
     * @return The priority of the event assignments, or NAN if undefined.
     */
    realtype get_priority() const { return priority_; }

    /**
     * @brief Check if the event assignment is evaluated using the state from
     * the time point at which the event is triggered or executed.
     * @return True if the event assignment is evaluated using the state from
     * the time point at which the event triggered, false otherwise.
     */
    bool uses_values_from_trigger_time() const {
        return use_values_from_trigger_time_;
    }

  private:
    /** The unique ID of this event. */
    std::string id_;

    /** Whether the event assignment is evaluated on the state from the time
     * point at which the event triggered (true), or at the time point at
     * which the event assignment is evaluated (false). */
    bool use_values_from_trigger_time_;

    /**
     * @brief Initial value of the trigger function.
     *
     * Events at t0 can only trigger if the initial value is set to `false`.
     * Must be specified during model compilation by setting the
     * `initialValue` attribute of an event trigger.
     */

    bool initial_value_ = true;

    /**
     * @brief The priority of the event assignments.
     *
     * When multiple events to be executed at the same time, their order is
     * determined by their priority. Higher priority event assignments are
     * executed first. If at least one priority is undefined (represented
     * by NaN), the order is undefined.
     */

    realtype priority_ = NAN;
};

/**
 * @brief PendingEvent struct
 *
 * Represents an event that has triggered and is waiting to be executed.
 */
struct PendingEvent {
    /** The event to be handled. */
    Event const& event;
    /** The index of `event` in the model */
    int idx;
    /**
     * The simulation state at which the discontinuity in which `event`
     * triggered was reached.
     * Only set if `event.uses_values_from_trigger_time()` is true.
     * The Heaviside variables in `mod` were already updated for this
     * discontinuity.
     */
    std::optional<SimulationState> state_at_trigger;
    /**
     * The time derivative of the state at `state_at_trigger`, if
     * `state_at_trigger` is set and sensitivities are computed.
     */
    std::optional<AmiVector> xdot_at_trigger;
    /**
     * Index of the discontinuity that was reached at `state_at_trigger`.
     * Only meaningful if `state_at_trigger` is set.
     */
    std::size_t trigger_disc_idx{0};
    /**
     * Index of the root function that defines the time of this event (see
     * `Discontinuity::tau_root_of`), or -1 for events at the initial time.
     * Its event-time sensitivity is used for this event's sensitivity
     * update.
     */
    int tau_root{-1};
};

/**
 * @brief Manages pending events.
 *
 * Stores events that trigger and are waiting to be handled.
 *
 * Manages the order of event execution based on their priority value.
 */
class EventQueue {
  public:
    /**
     * @brief EventQueue constructor
     */
    EventQueue() = default;

    /**
     * @brief Check if the queue is empty
     *
     * @return True if the queue is empty, false otherwise
     */
    bool empty() const { return pending_events_.empty(); }

    /**
     * @brief Push an event to the queue
     *
     * @param event The event to push
     */
    void push(PendingEvent event) { pending_events_.push_back(event); }

    /**
     * @brief Get the next event to handle and remove it from the queue
     *
     * @return The next event to handle
     * @throws std::runtime_error if there are no pending events
     */
    PendingEvent pop() {
        if (empty()) {
            throw std::runtime_error("No pending events");
        }

        // Sort events by priority from high to low.
        pending_events_.sort([](PendingEvent const& a, PendingEvent const& b) {
            // The priority is to NaN in AMICI if not defined.
            // In this case, the execution order is undefined,
            // so this does not need any special treatment.
            return a.event.get_priority() > b.event.get_priority();
        });

        // If there is any undefined (NaN) priority, the order of all
        // simultaneously executed events is undefined. We just proceed
        // with the first one in the list.
        if (std::any_of(
                pending_events_.begin(), pending_events_.end(),
                [](PendingEvent const& e) {
                    return std::isnan(e.event.get_priority());
                }
            )) {
            auto event = pending_events_.front();
            pending_events_.pop_front();
            return event;
        }

        // If there are multiple events with the same not-NaN priority,
        // then *their* ordering is random (not undefined).
        int num_equal_priority = 0;
        for (auto it = pending_events_.begin(); it != pending_events_.end();
             ++it) {
            if (it->event.get_priority()
                == pending_events_.front().event.get_priority()) {
                num_equal_priority++;
            } else {
                break;
            }
        }

        auto it = pending_events_.begin();
        if (num_equal_priority > 1) {
            // choose randomly among the events with the same priority
            std::advance(it, rand() % num_equal_priority);
        }

        auto event = *it;
        pending_events_.erase(it);
        return event;
    }

  private:
    /** The events waiting to be handled. */
    std::list<PendingEvent> pending_events_;
};
} // namespace amici

#endif // AMICI_EVENT_H

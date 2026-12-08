/*
 * Pure-integer GNSS / UTC / TAI / GPS-week / civil-date and WMM2025 decimal-year conversions.
 * Zero libm, zero double-precision arithmetic, and zero 64-bit integer divisions on 32-bit MCUs.
 * MIT licence.
 */
#include "mcu_geo_internal.h"

#define GNSS_GPS_UNIX_EPOCH_OFFSET_S 315964800ULL /* 1980-01-06T00:00:00Z - 1970-01-01T00:00:00Z */
#define GNSS_SECONDS_PER_WEEK        604800ULL

/* @implements REQ-TIME-LLR-001 */
static int32_t gnss_round_ns_to_us(int32_t ns)
{
    int32_t q = ns / 1000;
    int32_t r = ns - (q * 1000);
    if (r >= 500) {
        q++;
    } else if (r <= -500) {
        q--;
    } else {
        /* Remainder within (-500, 500): no rounding adjustment. */
    }
    return q;
}

/* @implements REQ-TIME-LLR-002 */
int64_t mcu_geo_days_from_civil(int32_t year, uint32_t month, uint32_t day)
{
    int32_t y = year - ((month <= 2U) ? 1 : 0);
    int32_t era = ((y >= 0) ? y : (y - 399)) / 400;
    int32_t yoe_i = y - (era * 400);
    uint32_t yoe = (uint32_t)yoe_i;
    uint32_t m_adj = (month > 2U) ? (month - 3U) : (month + 9U);
    uint32_t doy = ((((153U * m_adj) + 2U) / 5U) + day) - 1U;
    uint32_t doe = (((yoe * 365U) + (yoe / 4U)) - (yoe / 100U)) + doy;
    return (((int64_t)era * 146097LL) + (int64_t)doe) - 719468LL;
}

/* @implements REQ-TIME-LLR-002 */
void mcu_geo_civil_from_days(int32_t days, int32_t *year_out, uint32_t *month_out,
                             uint32_t *day_out)
{
    int32_t z = days + 719468;
    int32_t era = ((z >= 0) ? z : (z - 146096)) / 146097;
    int32_t doe_i = z - (era * 146097);
    uint32_t doe = (uint32_t)doe_i;
    uint32_t yoe = (((doe - (doe / 1460U)) + (doe / 36524U)) - (doe / 146096U)) / 365U;
    int32_t y = (int32_t)yoe + (era * 400);
    uint32_t doy = doe - (((365U * yoe) + (yoe / 4U)) - (yoe / 100U));
    uint32_t mp = ((5U * doy) + 2U) / 153U;
    uint32_t d = (doy - (((153U * mp) + 2U) / 5U)) + 1U;
    uint32_t m = (mp < 10U) ? (mp + 3U) : (mp - 9U);
    y += (m <= 2U) ? 1 : 0;
    *year_out = y;
    *month_out = m;
    *day_out = d;
}

/* @implements REQ-TIME-LLR-003 */
uint64_t mcu_geo_civil_to_utc_us(uint16_t year, uint8_t month, uint8_t day, uint8_t hour,
                                 uint8_t min, uint8_t sec, int32_t nano)
{
    uint64_t res;
    if ((year < 1970U) || (month < 1U) || (month > 12U) || (day < 1U) || (day > 31U)) {
        res = 0ULL;
    } else if ((hour > 23U) || (min > 59U) || (sec > 60U)) {
        res = 0ULL;
    } else {
        int64_t days = mcu_geo_days_from_civil((int32_t)year, (uint32_t)month, (uint32_t)day);
        int64_t total_s = (days * 86400LL) + ((int64_t)hour * 3600LL) + ((int64_t)min * 60LL) +
                          (int64_t)sec;
        int64_t total_us = (total_s * 1000000LL) + (int64_t)gnss_round_ns_to_us(nano);
        res = (total_us > 0) ? (uint64_t)total_us : 0ULL;
    }
    return res;
}

/* @implements REQ-TIME-LLR-004 */
uint64_t mcu_geo_gps_to_gps_epoch_us(uint16_t week, uint32_t itow_ms, int32_t ftow_ns)
{
    uint64_t res;
    if ((week == 0U) && (itow_ms == 0U)) {
        res = 0ULL;
    } else {
        uint64_t base_s = GNSS_GPS_UNIX_EPOCH_OFFSET_S + ((uint64_t)week * GNSS_SECONDS_PER_WEEK);
        uint64_t base_us = (base_s * 1000000ULL) + ((uint64_t)itow_ms * 1000ULL);
        int64_t total_us = (int64_t)base_us + (int64_t)gnss_round_ns_to_us(ftow_ns);
        res = (uint64_t)total_us;
    }
    return res;
}

/* @implements REQ-TIME-LLR-004 */
uint64_t mcu_geo_gps_to_utc_us(uint16_t week, uint32_t itow_ms, int32_t ftow_ns,
                               int8_t gps_utc_leap_s)
{
    uint64_t gps_us = mcu_geo_gps_to_gps_epoch_us(week, itow_ms, ftow_ns);
    uint64_t res;
    if (gps_us == 0ULL) {
        res = 0ULL;
    } else {
        int64_t utc_us = (int64_t)gps_us - ((int64_t)gps_utc_leap_s * 1000000LL);
        res = (uint64_t)utc_us;
    }
    return res;
}

/* @implements REQ-TIME-LLR-005 */
uint8_t mcu_geo_ubx_leap_to_dronecan(int8_t gps_utc_leap_s, bool valid)
{
    uint8_t res;
    if ((!valid) || (gps_utc_leap_s < 0)) {
        res = 0U;
    } else {
        uint32_t leap_u = (uint32_t)gps_utc_leap_s + 9U;
        res = (uint8_t)leap_u;
    }
    return res;
}

/* @implements REQ-TIME-LLR-005 */
bool mcu_geo_gnss_to_utc_us(uint64_t gnss_time_us, uint8_t time_standard, uint8_t num_leap_seconds,
                            uint64_t *utc_us_out)
{
    bool ok = false;
    if (gnss_time_us != 0ULL) {
        switch (time_standard) {
        case MCU_GEO_GNSS_TIME_UTC:
            *utc_us_out = gnss_time_us;
            ok = true;
            break;
        case MCU_GEO_GNSS_TIME_TAI:
            if (num_leap_seconds != 0U) {
                uint64_t delta_us = ((uint64_t)num_leap_seconds + 10ULL) * 1000000ULL;
                if (gnss_time_us >= delta_us) {
                    *utc_us_out = gnss_time_us - delta_us;
                    ok = true;
                }
            }
            break;
        case MCU_GEO_GNSS_TIME_GPS:
            if (num_leap_seconds >= 9U) {
                uint64_t delta_us = ((uint64_t)num_leap_seconds - 9ULL) * 1000000ULL;
                if (gnss_time_us >= delta_us) {
                    *utc_us_out = gnss_time_us - delta_us;
                    ok = true;
                }
            }
            break;
        default:
            break;
        }
    }
    return ok;
}

/* @implements REQ-TIME-LLR-006 */
float mcu_geo_wmm2025_utc_us_to_decimal_year(uint64_t utc_us)
{
    static const uint64_t k_year_start_us[6] = {
        1735689600000000ULL, /* 2025-01-01T00:00:00Z */
        1767225600000000ULL, /* 2026-01-01T00:00:00Z */
        1798761600000000ULL, /* 2027-01-01T00:00:00Z */
        1830297600000000ULL, /* 2028-01-01T00:00:00Z (leap year) */
        1861920000000000ULL, /* 2029-01-01T00:00:00Z */
        1893456000000000ULL, /* 2030-01-01T00:00:00Z */
    };
    static const float k_year_span_us[5] = {
        31536000.0e6f, 31536000.0e6f, 31536000.0e6f, 31622400.0e6f, 31536000.0e6f,
    };

    float res;
    if (utc_us == 0ULL) {
        res = MCU_GEO_WMM2025_FALLBACK_YEAR;
    } else if (utc_us <= k_year_start_us[0]) {
        res = MCU_GEO_WMM2025_MIN_YEAR;
    } else if (utc_us >= k_year_start_us[5]) {
        res = MCU_GEO_WMM2025_MAX_YEAR;
    } else {
        unsigned idx = 4U;
        for (unsigned i = 0U; i < 4U; ++i) {
            if (utc_us < k_year_start_us[i + 1U]) {
                idx = i;
                break;
            }
        }
        uint64_t elapsed_us = utc_us - k_year_start_us[idx];
        uint64_t hi_u = elapsed_us >> 16U;
        uint64_t lo_u = elapsed_us & 0xffffULL;
        float elapsed_f = ((float)(uint32_t)hi_u * 65536.0f) + (float)(uint32_t)lo_u;
        unsigned year_base = 2025U + idx;
        res = (float)year_base + (elapsed_f / k_year_span_us[idx]);
    }
    return res;
}

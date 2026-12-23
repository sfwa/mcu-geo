/*
 * Pure-integer GNSS / UTC / TAI / GPS-week / civil-date and WMM2025 decimal-year conversions.
 * Zero libm, zero double-precision arithmetic, and zero 64-bit integer divisions on 32-bit MCUs.
 * MIT licence.
 *
 * The calendar follows Howard Hinnant's day-number method: years start on 1 March, so the leap day
 * comes last, and repeat every 400 years (146097 days).  The month arithmetic uses the multiply and
 * shift constants of Neri and Schneider, "Euclidean affine functions and their application to
 * calendar algorithms" (2022).
 */
#include "mcu_geo_internal.h"

#define GNSS_GPS_UNIX_EPOCH_OFFSET_MS 315964800000ULL /* 1980-01-06T00:00:00Z since 1970-01-01 */
#define GNSS_MS_PER_WEEK              604800000U
#define GNSS_MS_PER_DAY               86400000U
#define GNSS_DAYS_PER_ERA             146097U /* 400 years */
#define GNSS_DAYS_PER_4_YEARS         1461U

#define GNSS_2025_US 1735689600000000ULL /* 2025-01-01T00:00:00Z */
#define GNSS_2030_US 1893456000000000ULL /* 2030-01-01T00:00:00Z */

/* Whole half-microseconds, plus one away from zero, halved: rounds to nearest, ties away from 0. */
/* @implements REQ-TIME-LLR-001 */
static int32_t gnss_round_ns_to_us(int32_t ns)
{
    const int32_t half_us = ns / 500;
    return (half_us + ((half_us < 0) ? -1 : 1)) / 2;
}

/* @implements REQ-TIME-LLR-002 */
int64_t mcu_geo_days_from_civil(int32_t year, uint32_t month, uint32_t day)
{
    int32_t era = year / 400;
    int32_t year_of_era = year - (era * 400);
    uint32_t m = month;
    if (month <= 2U) { /* January and February end the previous year */
        year_of_era -= 1;
        m += 12U;
    }
    if (year_of_era < 0) {
        year_of_era += 400;
        era -= 1;
    }
    const uint32_t yoe = (uint32_t)year_of_era;
    const uint32_t day_of_year = (((979U * m) - 2919U) >> 5U) + day; /* 1 March is 1 */
    const uint32_t day_of_era = (((yoe * 365U) + (yoe / 4U)) - (yoe / 100U)) + day_of_year;
    return (((int64_t)era * (int64_t)GNSS_DAYS_PER_ERA) + (int64_t)day_of_era) - 719469;
}

/* @implements REQ-TIME-LLR-002 */
void mcu_geo_civil_from_days(int32_t days, int32_t *year_out, uint32_t *month_out,
                             uint32_t *day_out)
{
    /* Count from INT32_MIN, day 131235 of the 400-year era that starts on 1 March of the year
     * -5878000, so that no input overflows. */
    const uint32_t z = (uint32_t)days + 0x80000000U;
    uint32_t era = z / GNSS_DAYS_PER_ERA;
    uint32_t day_of_era = (z - (era * GNSS_DAYS_PER_ERA)) + 131235U;
    if (day_of_era >= GNSS_DAYS_PER_ERA) {
        day_of_era -= GNSS_DAYS_PER_ERA;
        era += 1U;
    }
    /* Centuries, then years, in quarter days. */
    const uint32_t era_q = (4U * day_of_era) + 3U;
    const uint32_t century = era_q / GNSS_DAYS_PER_ERA;
    const uint32_t century_q = (era_q - (century * GNSS_DAYS_PER_ERA)) | 3U;
    const uint32_t yoc = century_q / GNSS_DAYS_PER_4_YEARS;
    const uint32_t day_of_year = (century_q - (yoc * GNSS_DAYS_PER_4_YEARS)) / 4U;
    /* The month in the upper 16 bits (3 is March, 14 is February), the day in the lower. */
    const uint32_t md = (2141U * day_of_year) + 197913U;
    uint32_t m = md >> 16U;
    uint32_t y = (era * 400U) + (century * 100U) + yoc;
    if (m > 12U) {
        m -= 12U;
        y += 1U;
    }
    *year_out = (int32_t)y - 5878000;
    *month_out = m;
    *day_out = ((md & 0xffffU) / 2141U) + 1U;
}

/* @implements REQ-TIME-LLR-003 */
uint64_t mcu_geo_civil_to_utc_us(uint16_t year, uint8_t month, uint8_t day, uint8_t hour,
                                 uint8_t min, uint8_t sec, int32_t nano)
{
    uint64_t res = 0ULL;
    if ((year >= 1970U) && (month >= 1U) && (month <= 12U) && (day >= 1U) && (day <= 31U) &&
        (hour <= 23U) && (min <= 59U) && (sec <= 60U)) {
        const int64_t days = mcu_geo_days_from_civil((int32_t)year, month, day);
        int64_t end_of_month = days + 1;
        if (day > 28U) { /* month 13 is January of the next year */
            end_of_month = mcu_geo_days_from_civil((int32_t)year, (uint32_t)month + 1U, 1U);
        }
        if (days < end_of_month) {
            const uint32_t ms_of_day = ((((((uint32_t)hour * 60U) + min) * 60U) + sec) * 1000U);
            const uint64_t whole_us = (((uint64_t)days * GNSS_MS_PER_DAY) + ms_of_day) * 1000U;
            const int64_t us = (int64_t)whole_us + (int64_t)gnss_round_ns_to_us(nano);
            res = (us > 0) ? (uint64_t)us : 0ULL;
        }
    }
    return res;
}

/* @implements REQ-TIME-LLR-004 */
uint64_t mcu_geo_gps_to_gps_epoch_us(uint16_t week, uint32_t itow_ms, int32_t ftow_ns)
{
    uint64_t res = 0ULL;
    if ((week != 0U) || (itow_ms != 0U)) {
        const uint64_t ms = (GNSS_GPS_UNIX_EPOCH_OFFSET_MS +
                             ((uint64_t)week * GNSS_MS_PER_WEEK)) + itow_ms;
        const uint64_t whole_us = ms * 1000U;
        const int64_t us = (int64_t)whole_us + (int64_t)gnss_round_ns_to_us(ftow_ns);
        res = (uint64_t)us;
    }
    return res;
}

/* @implements REQ-TIME-LLR-004 */
uint64_t mcu_geo_gps_to_utc_us(uint16_t week, uint32_t itow_ms, int32_t ftow_ns,
                               int8_t gps_utc_leap_s)
{
    uint64_t res = mcu_geo_gps_to_gps_epoch_us(week, itow_ms, ftow_ns);
    if (res != 0ULL) {
        const int32_t leap_us = (int32_t)gps_utc_leap_s * 1000000;
        const int64_t utc_us = (int64_t)res - (int64_t)leap_us;
        res = (uint64_t)utc_us;
    }
    return res;
}

/* @implements REQ-TIME-LLR-005 */
uint8_t mcu_geo_ubx_leap_to_dronecan(int8_t gps_utc_leap_s, bool valid)
{
    uint32_t leap = 0U;
    if (valid && (gps_utc_leap_s >= 0)) {
        leap = (uint32_t)gps_utc_leap_s + 9U;
    }
    return (uint8_t)leap;
}

/* @implements REQ-TIME-LLR-005 */
bool mcu_geo_gnss_to_utc_us(uint64_t gnss_time_us, uint8_t time_standard, uint8_t num_leap_seconds,
                            uint64_t *utc_us_out)
{
    int32_t offset_s = -1; /* negative: unknown standard or no leap-second information */
    if (time_standard == MCU_GEO_GNSS_TIME_UTC) {
        offset_s = 0;
    } else if (time_standard == MCU_GEO_GNSS_TIME_GPS) {
        offset_s = (int32_t)num_leap_seconds - 9;
    } else if ((time_standard == MCU_GEO_GNSS_TIME_TAI) && (num_leap_seconds != 0U)) {
        offset_s = (int32_t)num_leap_seconds + 10;
    } else {
        /* No conversion to UTC. */
    }
    bool ok = false;
    if (offset_s >= 0) {
        const uint32_t offset_us = (uint32_t)offset_s * 1000000U;
        if (gnss_time_us > offset_us) { /* 0 means "no time" in both scales */
            *utc_us_out = gnss_time_us - offset_us;
            ok = true;
        }
    }
    return ok;
}

/* @implements REQ-TIME-LLR-006 */
float mcu_geo_wmm2025_utc_us_to_decimal_year(uint64_t utc_us)
{
    float res;
    if (utc_us == 0ULL) {
        res = MCU_GEO_WMM2025_FALLBACK_YEAR;
    } else if (utc_us <= GNSS_2025_US) {
        res = MCU_GEO_WMM2025_MIN_YEAR;
    } else if (utc_us >= GNSS_2030_US) {
        res = MCU_GEO_WMM2025_MAX_YEAR;
    } else {
        /* Years of 365 days since 2025, from a count of 65.536 ms units that fits 32 bits. */
        const uint64_t units = (utc_us - GNSS_2025_US) >> 16U;
        float y = (float)(uint32_t)units * (65536.0e-6f / 31536000.0f);
        if (y > 3.0f) { /* 2028 has 366 days: lose one evenly over that year */
            const float lost = (y - 3.0f) * (1.0f / 366.0f);
            y -= (lost < (1.0f / 365.0f)) ? lost : (1.0f / 365.0f);
        }
        res = MCU_GEO_WMM2025_MIN_YEAR + y;
    }
    return res;
}

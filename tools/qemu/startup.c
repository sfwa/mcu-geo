/*
 * Bare-metal Cortex-M7 startup for QEMU mps2-an500 benchmarking.
 * Uses -icount shift=0 (1 ns/instruction, 25 MHz SysTick -> 40 instructions/tick)
 * and stack painting for exact stack high-water marks.  MIT licence.
 */
#include <stdint.h>

extern uint32_t _estack, _sstack, _sidata, _sdata, _edata, _sbss, _ebss;
int main(void);

#define SYST_CSR (*(volatile uint32_t *)0xE000E010U)
#define SYST_RVR (*(volatile uint32_t *)0xE000E014U)
#define SYST_CVR (*(volatile uint32_t *)0xE000E018U)
#define SCB_CCR  (*(volatile uint32_t *)0xE000ED14U)
#define CPACR    (*(volatile uint32_t *)0xE000ED88U)

static volatile uint32_t s_wraps;
static uint32_t *s_paint_top;

static int semihost(int op, void *arg)
{
    register int r0 __asm__("r0") = op;
    register void *r1 __asm__("r1") = arg;
    __asm__ volatile("bkpt 0xAB" : "+r"(r0) : "r"(r1) : "memory");
    return r0;
}

void qemu_print(const char *s)
{
    semihost(0x04, (void *)s);
}

void qemu_print_u64(uint64_t v)
{
    char buf[24];
    int i = 23;
    buf[i] = '\0';
    do {
        buf[--i] = (char)('0' + (v % 10U));
        v /= 10U;
    } while (v != 0U);
    qemu_print(&buf[i]);
}

void qemu_exit(void)
{
    semihost(0x18, (void *)0x20026U);
    for (;;) {
    }
}

void SysTick_Handler(void)
{
    s_wraps++;
}

void Fault_Handler(void)
{
    qemu_print("FAULT\n");
    qemu_exit();
}

void qemu_timer_start(void)
{
    SYST_CSR = 0U;
    s_wraps = 0U;
    SYST_RVR = 0x00FFFFFFU;
    SYST_CVR = 0U;
    SYST_CSR = 7U;
    while (SYST_CVR == 0U) {
    }
}

uint64_t qemu_instructions(void)
{
    uint32_t before, after, val;
    do {
        before = s_wraps;
        val = SYST_CVR;
        after = s_wraps;
    } while (before != after);
    return (((uint64_t)before << 24U) + (0x00FFFFFFU - val)) * 40U;
}

__attribute__((noinline)) void qemu_stack_paint(void)
{
    uint32_t sp;
    __asm__ volatile("mov %0, sp" : "=r"(sp));
    uint32_t *top = (uint32_t *)(uintptr_t)sp;
    for (uint32_t *p = &_sstack; p < top; ++p) {
        *p = 0xA5A5A5A5U;
    }
    s_paint_top = top;
}

__attribute__((noinline)) uint32_t qemu_stack_used(void)
{
    uint32_t *p = &_sstack;
    while (p < s_paint_top && *p == 0xA5A5A5A5U) {
        ++p;
    }
    return (uint32_t)((uintptr_t)s_paint_top - (uintptr_t)p);
}

void Reset_Handler(void)
{
#ifdef MCU_GEO_QEMU_TRAP_UNALIGNED
    SCB_CCR |= (1U << 3U); /* UNALIGN_TRP: trap any unaligned halfword/word access */
    __asm__ volatile("dsb\n isb");
#endif
#if defined(__ARM_FP)
    CPACR |= (0xFU << 20U);
    __asm__ volatile("dsb\n isb");
#endif
    const volatile uint32_t *src = &_sidata;
    for (volatile uint32_t *dst = &_sdata; dst < &_edata; ++dst) {
        *dst = *src++;
    }
    for (volatile uint32_t *dst = &_sbss; dst < &_ebss; ++dst) {
        *dst = 0U;
    }
    (void)main();
    qemu_exit();
}

__attribute__((section(".vectors"), used)) void (*const vectors[16])(void) = {
    (void (*)(void))&_estack,
    Reset_Handler,
    Fault_Handler,
    Fault_Handler,
    Fault_Handler,
    Fault_Handler,
    Fault_Handler,
    0,
    0,
    0,
    0,
    Fault_Handler,
    Fault_Handler,
    0,
    Fault_Handler,
    SysTick_Handler,
};

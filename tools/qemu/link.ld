/* Linker script for QEMU mps2-an500 (Cortex-M7): 4 MB ROM, 4 MB RAM, 16 MB PSRAM. */
ENTRY(Reset_Handler)
MEMORY {
    ROM (rx)   : ORIGIN = 0x00000000, LENGTH = 4M
    RAM (rwx)  : ORIGIN = 0x20000000, LENGTH = 4M
    PSRAM (rx) : ORIGIN = 0x60000000, LENGTH = 16M
}
_estack = ORIGIN(RAM) + LENGTH(RAM);
_sstack = _estack - 0x40000;
SECTIONS {
    .text : {
        KEEP(*(.vectors))
        *(.text*)
        *(.rodata*)
        . = ALIGN(4);
    } > ROM
    .ARM.exidx : { *(.ARM.exidx*) } > ROM
    .terrain_blob : {
        KEEP(*(.terrain_blob*))
        . = ALIGN(4);
    } > PSRAM
    _sidata = LOADADDR(.data);
    .data : {
        _sdata = .;
        *(.data*)
        . = ALIGN(4);
        _edata = .;
    } > RAM AT > ROM
    .bss (NOLOAD) : {
        _sbss = .;
        *(.bss*)
        *(COMMON)
        . = ALIGN(4);
        _ebss = .;
        end = .;
    } > RAM
}

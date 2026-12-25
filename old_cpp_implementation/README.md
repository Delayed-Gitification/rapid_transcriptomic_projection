# Archived C++20 Implementation (`old_cpp_implementation`)

This directory archives the initial C++20 prototype (`v1`) written before converting the project to Rust.
The **primary, maintained, bounded-memory implementation** is the Rust crate in `../src/` (`Cargo.toml`).

Key differences vs. the primary Rust implementation:
- This C++ archive does **not** include orphan PE mate eviction, `--max-mem` bucket spill-to-disk, or the `.bai` batch-boundary fix.
- Building this archive requires vendoring `libdeflate` v1.23 into `old_cpp_implementation/third_party/libdeflate`:
  ```bash
  mkdir -p third_party
  curl -sL https://github.com/ebiggers/libdeflate/archive/refs/tags/v1.23.tar.gz | tar -xz -C third_party
  mv third_party/libdeflate-1.23 third_party/libdeflate
  make -j4
  ```

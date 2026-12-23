# tools/

Linux tool binaries used by ISSM. They are **not stored in git**;
`packaging/linux/build_linux.sh` creates them automatically:

| File | Source |
|---|---|
| `tools/issm_matcher` | Built from `rust/issm_matcher` with `cargo build --release` |
| `tools/seqkit` | Official SeqKit release (`seqkit_linux_amd64.tar.gz`, MIT license) |

When running from source without these files, the app looks for `issm_matcher` and `seqkit` in `PATH`.

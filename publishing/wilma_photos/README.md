# Wilma Photos Folder (`publishing/wilma_photos/`)

Drop photos of **Wilma** (`.jpg`, `.jpeg`, `.png`, `.webp`) into this folder before or during the Gaia DR4 blitz!

How the packager uses this folder:
- Each time a new **Tier-1 planet discovery release** is compiled by `scripts/stage1_to_stage2_packager.py`, it automatically selects the next unused photo from this folder, copies it into `outreach/<RELEASE_ID>/wilma_photo.<ext>`, and records it in `publishing/wilma_registry.json` so no Wilma photo is ever reused across announcements.
- Dry-runs (`--include-demo`) preview the next available photo without marking it as used.
- Tip: Name files however you like (e.g., `wilma_01.jpg`, `wilma_couch.jpg`, `wilma_park.png`)—sorted filenames are picked in order.

"""Reviewed storage-only revisions with the same task contract as 6b331a5d."""

# Map only exact file contents. A later unreviewed edit changes the fingerprint.
_EQUIVALENT = {
    ('engine/config.py',
     'a38f8ce660b124c320c09d4fe0fe598eff555f5480700f968f1c5bcc7b17fd10'):
        '80a9b7b98f76640ed55442e3d11c63fa6ea23caa5090d2d20608202149e8e8d6',
    ('engine/resume.py',
     '6f3132214d32cada9e6ac80fa536d2cc1f977e544de862c82804d59fa1e0d063'):
        '0f9c99fd41a2bda9938038d9c18914d126f2d2bf520988b720dae02a742eb05c',
    ('engine/scheduler.py',
     '667ce11b69cfff35ddc4ec37dafc31aeb628da11db2e3ff7466476e6a7436ae5'):
        '66f964ec2048a053223ac1091aefd38bac36cfe1ad02739e5f617b1ad1ee7cb1',
    ('engine/storage.py',
     '14aba8bc843d405733196087a2365bcd131f5ebde0fcfce93207f820047e0508'):
        '4604b72eed513d502bfd900baef6bd1ace4e001b9dc420ce89c11213fb70a8ea',
    ('engine/scientific/batch_cache.py',
     'be8c5c2abd536dac0f16a10dbcf60164a066706c47898634d5afce45c68fe78f'):
        '2593c149501aaaaaee5d790626920dff215dfa63ee160b8dbf907eb5db3b8f95',
    ('engine/scheduler.py',
     '5f4e20e82f65d8ffcbb3b5aa48e6aa1309b680560385ac3b14e25a7fa70a5260'):
        '66f964ec2048a053223ac1091aefd38bac36cfe1ad02739e5f617b1ad1ee7cb1',
    ('engine/storage.py',
     'aabdc6d73322f71c03d80818e967dd1ffc850d25a1dc9d6fd60bbb4f20927b50'):
        '4604b72eed513d502bfd900baef6bd1ace4e001b9dc420ce89c11213fb70a8ea',
    ('engine/scientific/inputs.py',
     'b04031fc9b5b156da3b277b9c92c4d54815507c7b13f93ad37c402bef3da2dd5'):
        '3dd6ba62b06a67b96be7bf91b0b9e439ed13dada5781e6ab64254eeffe18cb92',
    ('engine/scheduler.py',
     'f99608516d45a80e0fd9c7d345485988df6749bc9dabdef628588934deb4f4bb'):
        '66f964ec2048a053223ac1091aefd38bac36cfe1ad02739e5f617b1ad1ee7cb1',
    ('engine/resume.py',
     '37c563bf0712fa8ea21c5bac14d4e8ecb440b83414c69908c07aec473441cc3c'):
        '0f9c99fd41a2bda9938038d9c18914d126f2d2bf520988b720dae02a742eb05c',
    ('engine/storage.py',
     '1f43e78b856c91e09f1ea59720dbe091264afd8ea3df23a9fb77a345b904d567'):
        '4604b72eed513d502bfd900baef6bd1ace4e001b9dc420ce89c11213fb70a8ea',
    ('engine/scientific/batch_cache.py',
     'be9c4665ed4bd7168c8705a1af69a1f76c639afae18a94cd900faa3e6b4de0cb'):
        '2593c149501aaaaaee5d790626920dff215dfa63ee160b8dbf907eb5db3b8f95',





    # Windowed WGS execution uses the same analytical commands and legacy input identities.
    ('engine/scheduler.py',
     '1df21c8b221eb5c42450602e91c6cf3562db479b6bc055f1d7e5be22a23cdbce'):
        '66f964ec2048a053223ac1091aefd38bac36cfe1ad02739e5f617b1ad1ee7cb1',
    ('engine/resume.py',
     'b6bdbb914a2b990bc16a6383c7f1801efe431845e068e54b977e00f693a93d8c'):
        '0f9c99fd41a2bda9938038d9c18914d126f2d2bf520988b720dae02a742eb05c',
    ('engine/storage.py',
     'a0a4b07c0bd23733b6ada66e8a1acd5c1af07abf60a725035e37e099f2145869'):
        '4604b72eed513d502bfd900baef6bd1ace4e001b9dc420ce89c11213fb70a8ea',
    ('engine/scientific/batch_cache.py',
     '677a70ebc77fff001044027b91d33938d523f441d373fa2546558811f6b63c8a'):
        '2593c149501aaaaaee5d790626920dff215dfa63ee160b8dbf907eb5db3b8f95',
    ('engine/scientific/graph.py',
     '49e6eb5ac86967c2320292cd16da196af3045a35e09e2777e3f1275ee7e070e0'):
        '7cca220d4abc27bfa0326e3e072537f7e812a7274cee575ff1f2bc6768ceac1b',
    ('engine/scientific/inputs.py',
     '801d4cd0137a571c287d682ebef770cb364568023e8196abfda892f9e9c91eee'):
        '3dd6ba62b06a67b96be7bf91b0b9e439ed13dada5781e6ab64254eeffe18cb92',
    ('engine/scientific/batches.py',
     '5f2d542c306e4d677e374b8b91ef2ac51e1d2f7060c35981100a12d1ea23aa8b'):
        'f08cfb175935ed69e8648f67dfe63f9b02046a6a60ef2fbda3bd5e8db0f4c538',
}


def compatible_digest(path, checksum):
    return _EQUIVALENT.get((path, checksum), checksum)

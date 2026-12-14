"""Every threshold the offline pipeline enforces, pinned from the NOVA repo.

Source of truth: /workspace/nova/config/config.yaml (loaded by
config/config_loader.py), repo state as of 2026-12-06, branch main.
If the subnet owner changes config.yaml, re-pin these before trusting a verdict.
"""

# --- nanobody_requirements (config.yaml) -------------------------------------
NUM_SEQUENCES = 1                 # submission must contain exactly this many sequences
MIN_SEQUENCE_LENGTH = 90          # reject if len(seq) < 90
MAX_SEQUENCE_LENGTH = 150         # reject if len(seq) > 150
MAX_HOMOPOLYMER_RUN = 6           # reject if max_run_length(seq) > 6
MAX_DI_REPEAT_PAIRS = 4           # reject if max_di_repeat_pairs(seq) > 4
REJECT_SIGNAL_PEPTIDES = True
SP_WINDOW = 12                    # sliding window size
SP_HYDRO_MIN_IN_WINDOW = 8        # >= 8 hydrophobic residues in a 12-aa window -> reject
SP_SCAN_PREFIX = 30               # only the first 30 aa are scanned
MAX_SIMILARITY_SCORE = 0.95       # metanano similarity to top sequences (skipped offline)
NUM_TOP_SEQUENCES = None          # None = all top sequences
ENFORCE_VHH_HALLMARKS = True      # H49 in {E, Q} and H50 == R (IMGT)
PSH_STRICT_REJECTION_THRESHOLD = 89   # reject if surface_hydrophobic_patches > 89
MIN_HUMAN_V_IDENTITY = 82         # ANARCI germline identity (skipped offline)
MIN_HUMAN_J_IDENTITY = 86

# --- germline_filtering (config.yaml) ----------------------------------------
V_NEIGHBORHOOD_CATEGORIES = {
    "V1": ["IGHV3-23"],
    "V2": ["IGHV3-66"],
    "V3": ["IGHV3-74"],
    "V4": ["IGHV3-7", "IGHV3-11", "IGHV3-43", "IGHV3-48", "IGHV3-53", "IGHV3-64"],
}
CDR3_LENGTH_MIN = 5               # epoch picks one allowed CDR3 length from range(5, 24)
CDR3_LENGTH_MAX = 23

# --- protein_selection.nanobody (config.yaml) --------------------------------
NANOBODY_TARGET = "P05231"
NANOBODY_CLIP_INTERVAL = (27, 212)  # clips the TARGET protein, not submitted sequences

# --- challenge seeding (utils/challenge.py @ 888e7e4, config.yaml L74-75) -----
RANDOM_VALID_REACTION = True   # config.yaml: random_valid_reaction
RXN_GROUP_FILTERING = True     # config.yaml: rxn_group_filtering
RXN_GROUPS = [
    [2, 3, 4, 5, 6, 11, 13, 15, 20, 23, 27, 29, 33, 44],
    [1, 7, 8, 9, 12, 14, 19, 21, 22, 28, 41, 42],
    [10, 16, 17, 18, 24, 25, 26, 30, 31, 32, 34, 35, 36, 37, 38, 39, 40, 43],
]
TOTAL_REACTIONS = 44           # random-off path: rxn:{seed % 44 + 1}

# --- utils/constants.py -------------------------------------------------------
ALLOWED_AAS = frozenset("ACDEFGHIKLMNPQRSTVWY")
HYDROPHOBIC = frozenset("AILMFWV")

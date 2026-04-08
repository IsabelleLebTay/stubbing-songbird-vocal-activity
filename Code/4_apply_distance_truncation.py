# Distance truncation using limited_amplitude (Lebeuf-Taylor et al. 2025)
# Requires: pip install limited_amplitude
# See https://github.com/isabelleLeworworthy/limited-amplitude

from limited_amplitude import estimate_distance_hawkears
import pandas as pd

hawkears_df1 = pd.read_csv(
    "0_Data/HawkEars tags/not_merged/amplitude_extraction_results.csv")

hawkears_df2 = pd.read_csv(
    "0_Data/HawkEars tags/not_merged/amplitude_extraction_high_recall_results.csv")

hawkears_df = pd.concat([hawkears_df1, hawkears_df2])
hawkears_df = hawkears_df[hawkears_df['start_time'] % 1 == 0]

# SM2=0: not using SM2 microphones; canopy=0: open harvest sites
metadata_df = pd.DataFrame({
    'location': hawkears_df['location'].unique(),
    'canopy': 0,
    'SM2': 0
})

result = estimate_distance_hawkears(hawkears_df, metadata_df)
result.to_csv(
    "0_Data/detections_distance_estimated.csv",
    index=False)

import streamlit as st
import primer3
from primer3 import calc_hairpin
from primer3 import calc_homodimer, calc_heterodimer
import pandas as pd

from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer
from reportlab.lib.styles import getSampleStyleSheet
from io import BytesIO

def gc_content(seq):
    gc = seq.count("G") + seq.count("C")
    return round((gc / len(seq)) * 100, 2)

def tm_wallace(seq):
    a = seq.count("A")
    t = seq.count("T")
    g = seq.count("G")
    c = seq.count("C")

    return 2 * (a + t) + 4 * (g + c)

def create_pdf_report(
    df,
    sequence_length,
    application
):

    buffer = BytesIO()

    doc = SimpleDocTemplate(buffer)

    styles = getSampleStyleSheet()

    content = []

    content.append(
        Paragraph(
            "PCR Primer Design Report",
            styles["Title"]
        )
    )

    content.append(Spacer(1,12))

    content.append(
        Paragraph(
            f"Sequence Length: {sequence_length} bp",
            styles["BodyText"]
        )
    )

    content.append(
        Paragraph(
            f"Application Mode: {application}",
            styles["BodyText"]
        )
    )

    content.append(
        Spacer(1,12)
    )

    content.append(
        Paragraph(
            "Top 5 Primer Pairs",
            styles["Heading2"]
        )
    )

    for _, row in df.iterrows():

        content.append(
            Paragraph(
                f"<b>Rank {row['Rank']}</b>",
                styles["Heading3"]
            )
        )

        content.append(
            Paragraph(
                f"Quality Score: {row['Quality Score']}",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Forward Primer: {row['Forward Primer']}",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Reverse Primer: {row['Reverse Primer']}",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Product Size: {row['Product Size']} bp",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Forward Tm: {row['Forward Tm']} °C",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Reverse Tm: {row['Reverse Tm']} °C",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                "<b>Hairpin Analysis</b>",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Forward Hairpin Tm: {row['Forward Hairpin Tm']} °C",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Reverse Hairpin Tm: {row['Reverse Hairpin Tm']} °C",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                "<b>Self-Dimer Analysis</b>",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Forward Self-Dimer Tm: {row['Forward Self-Dimer Tm']} °C",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Reverse Self-Dimer Tm: {row['Reverse Self-Dimer Tm']} °C",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                "<b>Cross-Dimer Analysis</b>",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Cross-Dimer Tm: {row['Cross-Dimer Tm']} °C",
                styles["BodyText"]
            )
        )

        if row["Assessment"] == "Recommended":

            color = "green"

        elif row["Assessment"] == "Caution":

            color = "orange"

        else:

            color = "red"

        content.append(
            Paragraph(
                f'<font color="{color}"><b>Assessment: {row["Assessment"]}</b></font>',
                styles["BodyText"]
            )
        )

        content.append(
            Spacer(1,8)
        )

        best = df.loc[
            df["Quality Score"].idxmax()
        ]

        content.append(
            Spacer(1,20)
        )

        content.append(
            Paragraph(
                "Best Primer Recommendation",
                styles["Heading2"]
            )
        )

        content.append(
            Paragraph(
                f"Rank {best['Rank']} selected as the best primer pair.",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                f"Quality Score: {best['Quality Score']}",
                styles["BodyText"]
            )
        )

        content.append(
            Spacer(1,20)
        )

        content.append(
            Paragraph(
                "Software Information",
                styles["Heading2"]
            )
        )

        content.append(
            Paragraph(
                "PCR Primer Design Assistant",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                "Developed by Kalindu Ariyawansha",
                styles["BodyText"]
            )
        )

        content.append(
            Paragraph(
                "Version 1.0",
                styles["BodyText"]
            )
        )

    doc.build(content)

    buffer.seek(0)

    return buffer

st.set_page_config(
    page_title="PCR Primer Design Assistant",
    page_icon="🧬",
    layout="wide"
)

st.title("🧪 PCR Primer Design Assistant")

# =====================================
# APPLICATION TYPE
# =====================================

application = st.selectbox(
    "Select Application",
    [
        "General PCR",
        "Colony PCR",
        "qPCR",
        "Gene Cloning"
    ]
)

# =====================================
# FASTA UPLOAD
# =====================================

uploaded_file = st.file_uploader(
    "Upload FASTA File",
    type=["fasta", "fa", "txt"]
)

sequence = ""

if uploaded_file:

    content = uploaded_file.read().decode("utf-8")

    lines = content.splitlines()

    for line in lines:

        if not line.startswith(">"):
            sequence += line.strip()

else:

    sequence = st.text_area(
        "Enter DNA Sequence"
    )

sequence = sequence.upper()

# =====================================
# DESIGN BUTTON
# =====================================

if len(sequence) >= 100:

    if len(sequence) < 100:

        st.error(
            "Sequence must be at least 100 bp."
        )

    else:

        if application == "General PCR":

            product_range = [[100, 1000]]
            opt_size = 20
            min_tm = 57
            max_tm = 63

        elif application == "qPCR":

            product_range = [[70, 200]]
            opt_size = 20
            min_tm = 59
            max_tm = 61

        elif application == "Colony PCR":

            product_range = [[200, 3000]]
            opt_size = 22
            min_tm = 57
            max_tm = 65

        elif application == "Gene Cloning":

            product_range = [[300, 5000]]
            opt_size = 24
            min_tm = 58
            max_tm = 65

        result = primer3.bindings.design_primers(
            {
                "SEQUENCE_TEMPLATE": sequence
            },
            {
                "PRIMER_OPT_SIZE": opt_size,
                "PRIMER_MIN_SIZE": 18,
                "PRIMER_MAX_SIZE": 25,

                "PRIMER_OPT_TM": 60.0,
                "PRIMER_MIN_TM": min_tm,
                "PRIMER_MAX_TM": max_tm,

                "PRIMER_MIN_GC": 40.0,
                "PRIMER_MAX_GC": 60.0,

                "PRIMER_PRODUCT_SIZE_RANGE": product_range,

                "PRIMER_NUM_RETURN": 5
            }
        )

        if result["PRIMER_PAIR_NUM_RETURNED"] > 0:

            primer_pairs = []

            num_pairs = result["PRIMER_PAIR_NUM_RETURNED"]

            for i in range(num_pairs):
                
                forward_tm = round(
                    result[f"PRIMER_LEFT_{i}_TM"],
                    2
                )

                reverse_tm = round(
                    result[f"PRIMER_RIGHT_{i}_TM"],
                    2
                )

                forward_gc = gc_content(
                    result[f"PRIMER_LEFT_{i}_SEQUENCE"]
                )

                reverse_gc = gc_content(
                    result[f"PRIMER_RIGHT_{i}_SEQUENCE"]
                )

                score = 100

                # Penalize Tm mismatch
                score -= abs(
                    forward_tm - reverse_tm
                ) * 10

                # Penalize poor GC content
                if forward_gc < 40 or forward_gc > 60:
                    score -= 10

                if reverse_gc < 40 or reverse_gc > 60:
                    score -= 10

                score = max(0, round(score))

                forward_seq = result[
                    f"PRIMER_LEFT_{i}_SEQUENCE"
                ]

                reverse_seq = result[
                    f"PRIMER_RIGHT_{i}_SEQUENCE"
                ]

                hairpin_f = calc_hairpin(
                    forward_seq
                )

                hairpin_r = calc_hairpin(
                    reverse_seq
                )

                dimer_f = calc_homodimer(
                    forward_seq
                )

                dimer_r = calc_homodimer(
                    reverse_seq
                )

                cross_dimer_obj = calc_heterodimer(
                    forward_seq,
                    reverse_seq
                )

                forward_hairpin_tm = round(
                    hairpin_f.tm, 2
                )

                reverse_hairpin_tm = round(
                    hairpin_r.tm, 2
                )

                forward_dimer_tm = round(
                    dimer_f.tm, 2
                )

                reverse_dimer_tm = round(
                    dimer_r.tm, 2
                )

                cross_dimer_tm = round(
                    cross_dimer_obj.tm, 2
                )

                issues = 0

                if forward_hairpin_tm > 45:
                    issues += 1

                if reverse_hairpin_tm > 45:
                    issues += 1

                if forward_dimer_tm > 45:
                    issues += 1

                if reverse_dimer_tm > 45:
                    issues += 1

                if cross_dimer_tm > 45:
                    issues += 1

                if issues == 0:

                    assessment = "Recommended"

                elif issues <= 2:

                    assessment = "Caution"

                else:

                    assessment = "Not Recommended"

                primer_pairs.append({
                    "Rank": i + 1,

                    "Quality Score": score,

                    "Forward Primer":
                        result[f"PRIMER_LEFT_{i}_SEQUENCE"],

                    "Reverse Primer":
                        result[f"PRIMER_RIGHT_{i}_SEQUENCE"],

                    "Forward Tm":
                        round(
                            result[f"PRIMER_LEFT_{i}_TM"],
                            2
                        ),

                    "Reverse Tm":
                        round(
                            result[f"PRIMER_RIGHT_{i}_TM"],
                            2
                        ),

                    "Product Size":
                        result[
                            f"PRIMER_PAIR_{i}_PRODUCT_SIZE"
                        ],

                    "Forward Length":
                        len(result[f"PRIMER_LEFT_{i}_SEQUENCE"]),

                    "Reverse Length":
                        len(result[f"PRIMER_RIGHT_{i}_SEQUENCE"]),

                    "Forward GC":
                        gc_content(
                            result[f"PRIMER_LEFT_{i}_SEQUENCE"]
                        ),

                    "Reverse GC":
                        gc_content(
                            result[f"PRIMER_RIGHT_{i}_SEQUENCE"]
                        ),

                    "Forward GC": forward_gc,
                    "Reverse GC": reverse_gc,

                    "Forward Hairpin Tm": forward_hairpin_tm,

                    "Reverse Hairpin Tm": reverse_hairpin_tm,

                    "Forward Self-Dimer Tm": forward_dimer_tm,

                    "Reverse Self-Dimer Tm": reverse_dimer_tm,

                    "Cross-Dimer Tm": cross_dimer_tm,

                    "Assessment": assessment,
                })

            df = pd.DataFrame(primer_pairs)

            st.subheader(
                "Top Primer Pairs"
            )

            st.dataframe(
                df,
                use_container_width=True,
                hide_index=True
            )

            selected_pair = st.selectbox(
                "Select Primer Pair",
                range(1, num_pairs + 1)
            )

            pair_index = selected_pair - 1

            forward_primer = result[
                f"PRIMER_LEFT_{pair_index}_SEQUENCE"
            ]

            reverse_primer = result[
                f"PRIMER_RIGHT_{pair_index}_SEQUENCE"
            ]

            forward_hairpin = calc_hairpin(
                forward_primer
            )

            reverse_hairpin = calc_hairpin(
                reverse_primer
            )

            forward_dimer = calc_homodimer(
                forward_primer
            )

            reverse_dimer = calc_homodimer(
                reverse_primer
            )

            cross_dimer = calc_heterodimer(
                forward_primer,
                reverse_primer
            )

            amplicon_size = result[
                f"PRIMER_PAIR_{pair_index}_PRODUCT_SIZE"
            ]

            forward_tm = round(
                result[f"PRIMER_LEFT_{pair_index}_TM"],
                2
            )

            reverse_tm = round(
                result[f"PRIMER_RIGHT_{pair_index}_TM"],
                2
            )

            st.success(
                "Primer Design Complete"
            )

            st.info(
                f"Application Mode: {application}"
            )

            st.subheader("Sequence Summary")

            st.write(
                f"Sequence Length: {len(sequence)} bp"
            )

            st.write(
                f"Sequence GC Content: {gc_content(sequence)} %"
            )

            st.subheader(
                "Forward Primer"
            )

            st.code(
                forward_primer
            )

            st.subheader(
                "Reverse Primer"
            )

            st.code(
                reverse_primer
            )

            st.subheader("Primer Statistics")

            st.table(
                {
                    "Parameter": [
                        "Length",
                        "GC %",
                        "Tm"
                    ],
                    "Forward Primer": [
                        len(forward_primer),
                        gc_content(forward_primer),
                        forward_tm
                    ],

                    "Reverse Primer": [
                        len(reverse_primer),
                        gc_content(reverse_primer),
                        reverse_tm
                    ]
                }
            )

            st.subheader("PCR Product")

            st.write(
                f"Expected Amplicon Size: {amplicon_size} bp"
            )

            st.subheader("Hairpin Analysis")

            forward_hairpin_tm = round(
                forward_hairpin.tm, 2
            )

            reverse_hairpin_tm = round(
                reverse_hairpin.tm, 2
            )

            if forward_hairpin_tm < 30:
                forward_risk = "✅ Low Risk"

            elif forward_hairpin_tm < 45:
                forward_risk = "⚠️ Moderate Risk"

            else:
                forward_risk = "❌ High Risk"

            if reverse_hairpin_tm < 30:
                reverse_risk = "✅ Low Risk"

            elif reverse_hairpin_tm < 45:
                reverse_risk = "⚠️ Moderate Risk"

            else:
                reverse_risk = "❌ High Risk"

            st.table(
                {
                    "Primer": [
                        "Forward",
                        "Reverse"
                    ],
                    "Hairpin Tm (°C)": [
                        forward_hairpin_tm,
                        reverse_hairpin_tm
                    ],
                    "Interpretation": [
                        forward_risk,
                        reverse_risk
                    ]
                }
            )

            st.subheader("Self-Dimer Analysis")

            forward_dimer_tm = round(
                forward_dimer.tm, 2
            )

            reverse_dimer_tm = round(
                reverse_dimer.tm, 2
            )

            if forward_dimer_tm < 30:
                forward_dimer_risk = "✅ Low Risk"

            elif forward_dimer_tm < 45:
                forward_dimer_risk = "⚠️ Moderate Risk"

            else:
                forward_dimer_risk = "❌ High Risk"

            if reverse_dimer_tm < 30:
                reverse_dimer_risk = "✅ Low Risk"

            elif reverse_dimer_tm < 45:
                reverse_dimer_risk = "⚠️ Moderate Risk"

            else:
                reverse_dimer_risk = "❌ High Risk"

            st.table(
                {
                    "Primer": [
                        "Forward",
                        "Reverse"
                    ],
                    "Dimer Tm (°C)": [
                        forward_dimer_tm,
                        reverse_dimer_tm
                    ],
                    "Interpretation": [
                        forward_dimer_risk,
                        reverse_dimer_risk
                    ]
                }
            )

            st.subheader("Cross-Dimer Analysis")

            cross_dimer_tm = round(
                cross_dimer.tm, 2
            )

            if cross_dimer_tm < 30:
                cross_dimer_risk = "✅ Low Risk"

            elif cross_dimer_tm < 45:
                cross_dimer_risk = "⚠️ Moderate Risk"

            else:
                cross_dimer_risk = "❌ High Risk"

            st.table(
                {
                    "Metric": [
                        "Cross-Dimer Tm (°C)",
                        "Interpretation"
                    ],
                    "Value": [
                        cross_dimer_tm,
                        cross_dimer_risk
                    ]
                }
            )

            st.subheader("Overall Primer Assessment")

            issues = 0

            # Tm difference
            if abs(forward_tm - reverse_tm) > 2:
                issues += 1

            # GC content
            if gc_content(forward_primer) < 40 or gc_content(forward_primer) > 60:
                issues += 1

            if gc_content(reverse_primer) < 40 or gc_content(reverse_primer) > 60:
                issues += 1

            # Hairpins
            if forward_hairpin_tm > 45:
                issues += 1

            if reverse_hairpin_tm > 45:
                issues += 1

            # Self-dimers
            if forward_dimer_tm > 45:
                issues += 1

            if reverse_dimer_tm > 45:
                issues += 1

            # Cross-dimer
            if cross_dimer_tm > 45:
                issues += 1

            if issues == 0:

                st.success(
                    "🟢 Recommended for PCR"
                )

            elif issues <= 2:

                st.warning(
                    "🟡 Use with Caution"
                )

            else:

                st.error(
                    "🔴 Not Recommended"
                )

            pdf_buffer = create_pdf_report(
                df,
                len(sequence),
                application
            )

            st.download_button(
                label="📄 Download PDF Report",
                data=pdf_buffer,
                file_name="primer_design_report.pdf",
                mime="application/pdf"
            )

        else:

            st.error(
                "No suitable primers found."
            )
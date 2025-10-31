PROBANDS = {
    "path": "VARCHAR(255)",
    "case_name":"VARCHAR(255)",
    "proband_name":"VARCHAR(255)",
    "source":"VARCHAR(255)"
}

VARIANTS = {
    "vcf_shorthand": "VARCHAR(255)",
    "chromosome": "VARCHAR(255)",
    "start": "INT",
    "stop": "INT",
    "reference": "VARCHAR(255)",
    "alternate": "VARCHAR(255)",
    "type": "VARCHAR(255)",
    "hgnc_ids": [],
}

MAIN = {
    "cdna": "VARCHAR(255)",
    "protein": "VARCHAR(255)",
    "allele1": "VARCHAR(255)",
    "allele2": "VARCHAR(255)",
    "zygosity": "VARCHAR(255)",
    "classification": "VARCHAR(255)",
    "location": "VARCHAR(255)",
    "exon": "INT",
    "effect": "VARCHAR(255)",
    "transcript": "VARCHAR(255)",
    "toReview": "BOOL",
    "includeInReport": "BOOL",
    "variantAssessment": "TEXT",
    "variantAssessmentLabels": [],
    "databaseReferences": {
        "dbSNP": "VARCHAR(255)",
        "omimRefs": "VARCHAR(255)",
        "omimMorbidRefs": "VARCHAR(255)"
    },
    "externalDatabases": {
        "ClinVar_Id": []
    }
}
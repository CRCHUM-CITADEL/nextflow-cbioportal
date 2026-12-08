process MAF_PHASING {
    label 'python'

    input:
    path(mutations_file)

    output:
    path("phasing/data_mutations.txt")

    script:
    """
    mkdir -p phasing
    maf_phasing.py ${mutations_file} --out phasing/data_mutations.txt
    """

    stub:
    """
    mkdir -p phasing
    cp ${mutations_file} phasing/data_mutations.txt
    """
}

import java.nio.file.Files
import java.nio.file.Path

include { samplesheetToList } from 'plugin/nf-schema'

def inputPath(value, Path base, String name, boolean directory = false) {
    if (!value) {
        error "Provide ${name}"
    }
    def path = base.resolve(value.toString()).toAbsolutePath().normalize()
    if (directory ? !Files.isDirectory(path) : !Files.isRegularFile(path)) {
        error "Missing ${directory ? 'directory' : 'file'} for ${name}: ${path}"
    }
    path
}

def readSamplesheet(input, Path schema, String dataColumn) {
    def sheet = inputPath(input, launchDir, '--input')
    def rows = samplesheetToList(sheet, schema)
    if (!rows) {
        error 'The samplesheet must contain at least one data row'
    }
    def labels = [] as Set
    rows.collect { meta, data ->
        def id = meta.label ?: meta.sample
        if (!labels.add(id)) {
            error "Duplicate samplesheet label '${id}'. Set a unique label for each row."
        }
        def path = inputPath(data, sheet.parent, "${dataColumn} for ${id}")
        tuple([id: id, sample: meta.sample, sex: meta.sex ?: '0'], path)
    }
}

def referenceFiles(value) {
    def fasta = inputPath(value, launchDir, '--fasta')
    if (fasta.name.endsWith('.gz') || fasta.name.endsWith('.bgz')) {
        error '--fasta requires an uncompressed reference FASTA with an adjacent .fai'
    }
    def fai = inputPath("${fasta}.fai", launchDir, 'reference FASTA index')
    tuple(fasta, fai)
}

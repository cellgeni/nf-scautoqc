#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process gather_matrices {

  tag "${samp}"

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/1_gathered_objects", mode: 'copy', saveAs: {filename -> "${samp}.${filename}"}

  input:
  val(samp)
  path(cr_gene), stageAs: "filteredSS"
  path(cr_velo), stageAs: "filteredVelo"
  path(cb_h5)
  val(cell_or_nuclei)

  output:
  tuple val(samp), path("*gene_velo_cellbender.filtered.h5ad"), emit: obj

  script:
  """
  python ${projectDir}/bin/gather_matrices.py --cr_gene ${cr_gene} --cr_velo ${cr_velo} --cb_h5 ${cb_h5} --cell_or_nuclei ${cell_or_nuclei} --gather_mode ${params.gather_mode} --keep_genes ${params.keep_genes}
  """
}

process run_qc {

  tag "${samp}"

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/2_qc_objects", pattern: '*.h5ad', mode: 'copy'
  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/2_qc_plots_individual", pattern: '*.png', mode: 'copy'

  input:
  tuple val(samp), path(gath_out)

  output:
  tuple val(samp), path("*_postqc.h5ad"), path("*.csv"), emit: samp_obj
  path("*.png")

  script:
  """
  export BASE_DIR=${projectDir}
  python ${projectDir}/bin/qc.py --sample_id ${samp} --metrics_csv ${params.metrics_csv} --celltypist_model ${params.celltypist_model} --qc_mode ${params.qc_mode} --gath_obj ${gath_out} --gmm_cutoff ${params.gmm_cutoff} --consensus_floor ${params.consensus_floor}
  """
}

process subset_object {

  tag "${samp}"

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/2_qc_objects", pattern: '*.h5ad', mode: 'copy', saveAs: {filename -> "${samp}_${filename}"}

  input:
  val(samp)

  output:
  tuple val(samp), path("*_subsetted.h5ad"), emit: samp_obj

  script:
  """
  python ${projectDir}/bin/subset.py --sample_id ${samp} --cr_prefix ${params.cr_prefix} --limits_csv ${params.limits_csv}
  """
}

process find_doublets {

  tag "${samp}"

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/3_doublet_scores", pattern: '*.csv', mode: 'copy'

  input:
  tuple val(samp), path(qc_out), path(qc_thres)

  output:
  tuple val(samp), path("*_scrublet.csv")

  script:
  def filter_column = ""
  if (params.qc_mode == "multires") {
    filter_column = "cluster_passed_qc"
  } else {
    filter_column = "good_qc_cluster_mito80"  
  }
  
  """
  python ${projectDir}/bin/flag_doublet.py --filter ${filter_column} --samp ${samp} --input ${qc_out}
  """

}


process pool_all {

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/", pattern: '*.csv', mode: 'copy'

  memory {
      def numSamples = samp.size()
      def baseMemory = 10.GB
      def perSampleMemory = 1.65.GB * numSamples
      def requestedMemory = [baseMemory, perSampleMemory].max()
      return (requestedMemory * task.attempt) as nextflow.util.MemoryUnit
  }

  input:
  val(samp)
  path(qc_out)
  path(ranges_out)
  val(numSamples)

  output:
  path("scautoqc_pooled0.h5ad"), emit: obj
  path("qc_thresholds.csv"), optional: true
  val(numSamples), emit: numSamples

  script:
  """
  python ${projectDir}/bin/pool_all.py --samples ${samp.join(",")} --objects ${qc_out.join(",")} --ranges ${ranges_out.join(",")}
  """
}

process finalize_qc {

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/", pattern: '*.h5ad', mode: 'copy'
  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/5_6_qc_plots_overall", pattern: '*.png', mode: 'copy'
  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/", pattern: '*.csv', mode: 'copy'

  memory {
      def inputSizeGB = pool_out.size() / (1024 * 1024 * 1024)
      def baseMemory = 16.GB
      def memoryMultiplier = 6.5
      def requestedMemory = baseMemory + (inputSizeGB * memoryMultiplier).GB
      return (requestedMemory * task.attempt) as nextflow.util.MemoryUnit
  }

  input:
  path(pool_out)
  path(scr_out)
  val(numSamples)

  output:
  path("scautoqc_pooled_filtered.h5ad"), emit: obj
  path("scautoqc_pooled.h5ad")
  path("*.png")
  path("sample_passqc_df.csv")

  script:
  """
  export BASE_DIR=${projectDir}
  python ${projectDir}/bin/finalize_qc.py --obj ${pool_out} --scr ${scr_out.join(",")} --meta ${params.metadata} --qc_mode ${params.qc_mode}
  """
}

process finalize_qc_basic {

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/", pattern: '*.h5ad', mode: 'copy'

  memory {
      def inputSizeGB = pool_out.size() / (1024 * 1024 * 1024)
      def baseMemory = 16.GB
      def memoryMultiplier = 6.5
      def requestedMemory = baseMemory + (inputSizeGB * memoryMultiplier).GB
      return (requestedMemory * task.attempt) as nextflow.util.MemoryUnit
  }
    
  input:
  path(pool_out)
  path(scr_out)
  val(numSamples)

  output:
  path("scautoqc_pooled_basic.h5ad"), emit: obj

  script:
  """
  export BASE_DIR=${projectDir}
  python ${projectDir}/bin/finalize_qc_basic.py --obj ${pool_out} --scr ${scr_out.join(",")} --meta ${params.metadata}
  """
}

// Shared command for integrate (scVI, GPU) and embed (PCA/UMAP only, CPU)
def integrationCommand(name, batch_key, subset_key, subset_values, hvg_batch_key, obj) {
  def args = [
    "--obj ${obj}",
    batch_key ? "--batch '${batch_key}'" : "",
    name ? "--name '${name}'" : "",
    subset_key ? "--subset_key '${subset_key}' --subset_values '${subset_values}'" : "",
    "--n_top_genes ${params.n_top_genes}",
    "--hvg_strategy ${params.hvg_strategy}",
    hvg_batch_key ? "--hvg_batch_key '${hvg_batch_key}'" : "",
    "--hvg_span ${params.hvg_span}",
    "--from_scautoqc ${params.from_scautoqc}",
  ].findAll { it }
  return "python ${projectDir}/bin/integration.py ${args.join(' ')}"
}

// Named rows publish to 6_integration/<name>/; the unnamed default keeps the old layout
process integrate {

  tag "${name ?: 'default'}"

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}${name ? '/6_integration/' + name : ''}", pattern: '*.h5ad', mode: 'copy'
  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/${name ? '6_integration/' + name : '5_6_qc_plots_overall'}", pattern: '*.png', mode: 'copy'
  publishDir "${launchDir}/scautoqc-results-${params.project_tag}/${name ? '6_integration/' + name : '6_models'}", pattern: '*.pkl', mode: 'copy'

  memory {
      def inputSizeGB = Math.ceil(qc2_out.size() / (1024 * 1024 * 1024)) as int
      def requestedGB = Math.max(8, (Math.ceil((inputSizeGB * 18) / 8) as int) * 8)
      return (requestedGB.GB * task.attempt) as nextflow.util.MemoryUnit
  }

  input:
  tuple val(name), val(batch_key), val(subset_key), val(subset_values), val(hvg_batch_key), path(qc2_out)

  output:
  path("scautoqc_integrated*.h5ad")
  path("*.png")
  path("*.pkl")

  script:
  """
  ${integrationCommand(name, batch_key, subset_key, subset_values, hvg_batch_key, qc2_out)}
  """
}

process embed {

  tag "${name ?: 'default'}"

  publishDir "${launchDir}/scautoqc-results-${params.project_tag}${name ? '/6_integration/' + name : ''}", pattern: '*.h5ad', mode: 'copy'

  memory {
      def inputSizeGB = Math.ceil(qc2_out.size() / (1024 * 1024 * 1024)) as int
      def requestedGB = Math.max(8, (Math.ceil((inputSizeGB * 18) / 8) as int) * 8)
      return (requestedGB.GB * task.attempt) as nextflow.util.MemoryUnit
  }

  input:
  tuple val(name), val(batch_key), val(subset_key), val(subset_values), val(hvg_batch_key), path(qc2_out)

  output:
  path("scautoqc_integrated*.h5ad")

  script:
  """
  ${integrationCommand(name, '', subset_key, subset_values, hvg_batch_key, qc2_out)}
  """
}

// Rows to integrate: [name, batch_key, subset_key, subset_values, hvg_batch_key, obj].
// Without --integration_sheet there is one unnamed row built from the global params.
def integrationRows() {
  if (!params.integration_sheet) {
    def batch = (params.batch_key ?: '').toString().trim()
    if (!batch) {
      throw new IllegalArgumentException("Set --batch_key (or --batch_key none for PCA/UMAP without integration), or use --integration_sheet.")
    }
    return [['', batch.equalsIgnoreCase('none') ? '' : batch, '', '', (params.hvg_batch_key ?: '').toString(), '']]
  }

  def sheet = file(params.integration_sheet)
  if (!sheet.exists()) {
    throw new IllegalArgumentException("Integration sheet not found: ${params.integration_sheet}")
  }
  def rows = sheet.splitCsv(header: true).collect { row ->
    def clean = { key -> (row[key] ?: '').toString().trim() }
    def name = clean('name')
    if (!(name ==~ /^[A-Za-z0-9._-]+$/)) {
      throw new IllegalArgumentException("Integration sheet: name '${name}' must be non-empty and use only letters, digits, '.', '_' or '-'.")
    }
    def batch = clean('batch_key')
    if (batch.equalsIgnoreCase('none')) {
      batch = ''
    }
    def subsetKey = clean('subset_key')
    def subsetValues = clean('subset_values')
    if (!subsetKey != !subsetValues) {
      throw new IllegalArgumentException("Integration sheet row '${name}': give both subset_key and subset_values, or neither.")
    }
    def hvgBatch = clean('hvg_batch_key') ?: (params.hvg_batch_key ?: '').toString()
    [name, batch, subsetKey, subsetValues, hvgBatch, clean('obj')]
  }
  def names = rows.collect { it[0] }
  def duplicated = names.findAll { n -> names.count(n) > 1 }.unique()
  if (duplicated) {
    throw new IllegalArgumentException("Integration sheet: duplicated names ${duplicated}")
  }
  if (!rows) {
    throw new IllegalArgumentException("Integration sheet ${params.integration_sheet} has no rows.")
  }
  return rows
}

// Pair every sheet row with the pooled object made earlier in the run
def rowsForObject(objChannel) {
  def rows = integrationRows()
  if (rows.any { it[5] }) {
    log.warn "The integration sheet 'obj' column is only used by -entry only_integrate; ignoring it."
  }
  return Channel.fromList(rows).combine(objChannel).map { r -> r[0..4] + [r[6]] }
}

// Rows with a batch key go to scVI on GPU; rows without one get PCA/UMAP on CPU
workflow run_integrations {
  take:
  jobs

  main:
  def split = jobs.branch {
    scvi: it[1]
    pca: true
  }
  integrate(split.scvi)
  embed(split.pca)
}

// Find a sample's filtered Cell Ranger matrix. `dir` can be a `count` output folder,
// a `multi` run folder, either one's `outs/`, or a `multi` per-sample folder.
// `multi` writes per-sample matrices to outs/per_sample_outs/<sample>/ as
// sample_filtered_feature_bc_matrix(.h5). A pooled run (e.g. 10x Flex) holds several
// samples, so its run-level matrix is never used when per-sample outputs exist.
def cellrangerFilteredMatrix(dir, sample) {
    def names = [
        'filtered_feature_bc_matrix.h5',
        'sample_filtered_feature_bc_matrix.h5',
        'filtered_feature_bc_matrix',
        'sample_filtered_feature_bc_matrix'
    ]
    def perSampleRoots = ["${dir}/outs/per_sample_outs", "${dir}/per_sample_outs"].findAll { file(it).isDirectory() }
    def dirs = perSampleRoots ? perSampleRoots.collect { "${it}/${sample}" } : [dir, "${dir}/outs"]
    for (d in dirs) {
        def name = names.find { file("${d}/${it}").exists() }
        if (name) return "${d}/${name}"
    }
    throw new IllegalArgumentException("No filtered Cell Ranger matrix for sample '${sample}' in ${dirs.join(', ')}")
}

// Find a sample's Cell Ranger folder under --cr_prefix: <prefix>/<sample>, or, for a
// sample inside a pooled `multi` run, <prefix>/<run>/outs/per_sample_outs/<sample>.
def cellrangerSampleDir(prefix, sample) {
    def direct = file("${prefix}/${sample}")
    if (direct.exists()) return direct.toRealPath().toString()
    def hits = files("${prefix}/*/outs/per_sample_outs/${sample}", type: 'dir')
    if (hits.size() == 1) return hits[0].toRealPath().toString()
    def found = hits ? "found ${hits.size()} matches: ${hits.join(', ')}" : 'found none'
    throw new IllegalArgumentException("Cell Ranger output for sample '${sample}': expected ${prefix}/${sample} or one ${prefix}/*/outs/per_sample_outs/${sample}, ${found}")
}

// Function to detect CSV format and create standardized channels
def createInputChannels(samplefile) {
    // Read first line to detect format
    def firstLine = file(samplefile).readLines()[0]
    def hasHeaders = firstLine.contains('sampleID')
    // Report the inputs actually used; ss_out only applies to STARsolo
    def useStarsolo = hasHeaders ? firstLine.contains('path_to_starsolo') : params.ss_prefix as boolean
    def useCellranger = hasHeaders ? firstLine.contains('path_to_cellranger') : !params.ss_prefix
    def useCellbender = hasHeaders ? firstLine.contains('path_to_cellbender') : params.cb_prefix as boolean
    def sources = []
    if (useCellranger) sources << 'Cell Ranger'
    if (useStarsolo) sources << "STARsolo (${params.ss_out})"
    if (useCellbender) sources << "CellBender (${params.cellbender_input})"
    println "Using ${sources.join(' + ')} output"
    if (hasHeaders) {
        // New format: CSV with full column headers
        println "Detected the CSV format with headers"
        return Channel.fromPath(samplefile)
            .splitCsv(header: true)
            .multiMap { row ->
                samp: row.sampleID
                cr_gene: firstLine.contains('path_to_cellranger') ? 
                    cellrangerFilteredMatrix(row.path_to_cellranger, row.sampleID) :
                    "${row.path_to_starsolo}/output/${params.ss_out}/filtered/"
                cr_velo: row.path_to_starsolo ? 
                    "${row.path_to_starsolo}/output/Velocyto/raw/" : []
                cb_h5: row.path_to_cellbender ? 
                    "${row.path_to_cellbender}/${params.cellbender_input}" : []
                ss_gene: row.path_to_starsolo ? 
                    "${row.path_to_starsolo}/output/${params.ss_out}/filtered/" : []
                cell_or_nuclei: row.cell_or_nuclei ?: 'cell'
            }
    } else {
        // Legacy format: CSV with just sampleIDs + prefixes
        println "Detected the legacy format (CSV with sample IDs + prefixes)"
        return Channel.fromPath(samplefile)
            .splitCsv(header: false)
            .flatten()
            .map { it ->
                def resolvedPath = params.ss_prefix ?
                    "readlink -f ${params.ss_prefix}/${it}".execute().text.trim() :
                    cellrangerSampleDir(params.cr_prefix, it)
                [it, resolvedPath]
            }
            .multiMap { it, resolvedPath ->
                samp: it
                cr_gene: "${params.ss_prefix}" == "" ? 
                    cellrangerFilteredMatrix(resolvedPath, it) :
                    "${resolvedPath}/output/${params.ss_out}/filtered/"
                cr_velo: "${params.ss_prefix}" == "" ? [] : 
                    "${resolvedPath}/output/Velocyto/raw/"
                cb_h5: "${params.cb_prefix}" == "" ? [] : 
                    "${params.cb_prefix}/${it}/${params.cellbender_input}"
                ss_gene: "${params.ss_prefix}" == "" ? [] : 
                    "${resolvedPath}/output/${params.ss_out}/filtered/"
                cell_or_nuclei: "${params.cell_or_nuclei}" // default value for legacy format
            }
    }
}


workflow all {
  def samples = createInputChannels("${params.SAMPLEFILE}")

  gather_matrices(samples.samp, samples.cr_gene, samples.cr_velo, samples.cb_h5, samples.cell_or_nuclei)
  run_qc(gather_matrices.out.obj)
  find_doublets(run_qc.out.samp_obj)

  def samp_collected = run_qc.out.samp_obj.collect(){ it[0] }
  def numSamples = samp_collected.map { it.size() }

  pool_all(samp_collected, run_qc.out.samp_obj.collect() { it[1] }, run_qc.out.samp_obj.collect() { it[2] }, numSamples)
  finalize_qc(pool_all.out.obj, find_doublets.out.collect(){ it[1] }, pool_all.out.numSamples)
  run_integrations(rowsForObject(finalize_qc.out.obj))
}

workflow only_qc {
  def samples = createInputChannels("${params.SAMPLEFILE}")

  gather_matrices(samples.samp, samples.cr_gene, samples.cr_velo, samples.cb_h5, samples.cell_or_nuclei)
  run_qc(gather_matrices.out.obj)
  find_doublets(run_qc.out.samp_obj)
}

workflow after_qc {
  def samples = createInputChannels("${params.SAMPLEFILE}")

  def samp_collected = samples.samp.collect()
  def numSamples = samp_collected.map { it.size() }

  def objects = Channel.fromPath("${params.postqc_path}/*.h5ad").collect()
  def ranges = Channel.fromPath("${params.postqc_path}/*_qc_thresholds.csv")
       .collect()
       .ifEmpty([file("${projectDir}/bin/subset.py")])
  def scrublets = Channel.fromPath("${params.scrublet_path}/*.csv").collect()

  pool_all(samp_collected, objects, ranges, numSamples)
  finalize_qc(pool_all.out.obj, scrublets, pool_all.out.numSamples)
  run_integrations(rowsForObject(finalize_qc.out.obj))
}

workflow until_integrate {
  def samples = createInputChannels("${params.SAMPLEFILE}")

  gather_matrices(samples.samp, samples.cr_gene, samples.cr_velo, samples.cb_h5, samples.cell_or_nuclei)
  run_qc(gather_matrices.out.obj)
  find_doublets(run_qc.out.samp_obj)

  def samp_collected = run_qc.out.samp_obj.collect(){ it[0] }
  def numSamples = samp_collected.map { it.size() }

  pool_all(samp_collected, run_qc.out.samp_obj.collect() { it[1] }, run_qc.out.samp_obj.collect() { it[2] }, numSamples)
  finalize_qc(pool_all.out.obj, find_doublets.out.collect(){ it[1] }, pool_all.out.numSamples)
}

workflow only_integrate {
  def jobs
  if (params.integration_sheet) {
    jobs = Channel.fromList(integrationRows()).map { r ->
      def obj = r[5] ?: params.path_for_scvi
      if (!obj) {
        throw new IllegalArgumentException("Integration sheet row '${r[0]}': set an obj column or --path_for_scvi.")
      }
      r[0..4] + [file(obj, checkIfExists: true)]
    }
  } else {
    def row = integrationRows()[0]
    if (params.path_for_scvi.endsWith('.csv')) {
      println "Detected the CSV file with multiple objects to integrate"
      // Name each object after its file so outputs do not overwrite each other
      jobs = Channel.fromPath("${params.path_for_scvi}")
        .splitCsv(header: false)
        .flatten()
        .map { path -> def f = file(path, checkIfExists: true); [f.baseName] + row[1..4] + [f] }
    } else {
      jobs = Channel.fromPath("${params.path_for_scvi}", checkIfExists: true).map { f -> row[0..4] + [f] }
    }
  }
  run_integrations(jobs)
}

workflow subset {
  Channel.fromPath("${params.SAMPLEFILE}")
       .splitCsv (header: false) 
       .flatten()
       .set {samples}
  subset_object(samples)

  find_doublets(subset_object.out.samp_obj)

  def samp_collected = subset_object.out.samp_obj.collect(){ it[0] }
  def numSamples = samp_collected.map { it.size() }

  pool_all(samp_collected, subset_object.out.samp_obj.collect() { it[1] }, subset_object.out.samp_obj.collect() { it[2] }, numSamples)
  finalize_qc_basic(pool_all.out, find_doublets.out.collect(){ it[1] }, pool_all.out.numSamples)
}

workflow subset_new {
  params.rng = "$projectDir/bin/subset.py"
  opt_file = file(params.rng)

  Channel.fromPath("${params.SAMPLEFILE}")
       .splitCsv (header: false) 
       .flatten()
       .set {samples}
  subset_object(samples)

  for_doubs = subset_object.out.samp_obj.map { it + [ opt_file ] }
  find_doublets(for_doubs)
  
  def samp_collected = subset_object.out.samp_obj.collect(){ it[0] }
  def numSamples = samp_collected.map { it.size() }
  
  pool_all(samp_collected, subset_object.out.samp_obj.collect() { it[1] }, opt_file, numSamples)
  finalize_qc_basic(pool_all.out.obj, find_doublets.out.collect(){ it[1] }, pool_all.out.numSamples)
}
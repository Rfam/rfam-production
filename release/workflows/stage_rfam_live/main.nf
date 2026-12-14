process mysql_dump {
    errorStrategy 'retry'
    maxRetries 2
    memory { 16.GB * task.attempt }
    time '24h'

    input:
        val(_flag)
    
    output:
        val('mysqldump_done')
    
    script:
    """
    # mysqldump `python $params.rfamprod/scripts/view/mysql_options.py $params.db` --single-transaction --add-locks --lock-tables --add-drop-table --dump-date --comments --allow-keywords --max-allowed-packet=1G --no-create-db rfam_live > $params.release/rfam_live_rel_${params.releasex}.sql
    # sed -i.bak '/USE `rfam_live`;/d' $params.release/rfam_live_rel_${params.releasex}.sql
    MYSQL_PWD='${params.db.password}' mysqldump \
        --host=${params.db.host} \
        --port=${params.db.port} \
        --user=${params.db.user} \
        --single-transaction \
        --add-locks \
        --lock-tables \
        --add-drop-table \
        --dump-date \
        --comments \
        --allow-keywords \
        --max-allowed-packet=1G \
        --no-create-db \
        ${params.db.name} \
        > ${params.release}/rfam_live_rel_${params.releasex}.sql
    
    sed -i.bak '/USE `rfam_live`;/d' ${params.release}/rfam_live_rel_${params.releasex}.sql
    """
}

process restore_mysql {
    errorStrategy 'retry'
    maxRetries 2
    memory { 24.GB * task.attempt }
    time { 30.h * task.attempt }
    
    input:
        val(mysqldump_done)
    
    output:
        val('done')
    
    script:
    """
    #mysql `python $params.rfamprod/scripts/view/mysql_options.py $params.db_rel` <<< "Create schema $params.db_schema_name;Use $params.db_schema_name;source $params.release/rfam_live_rel_${params.releasex}.sql;"
    #mysql `python $params.rfamprod/scripts/view/mysql_options.py $params.db_pub` <<< "Create schema $params.db_schema_name;Use $params.db_schema_name;source $params.release/rfam_live_rel_${params.releasex}.sql;"

    # Restore to release database (db_rel)
    MYSQL_PWD='${params.db_rel.password}' mysql \
        --host=${params.db_rel.host} \
        --port=${params.db_rel.port} \
        --user=${params.db_rel.user} \
        -e "CREATE DATABASE IF NOT EXISTS ${params.db_schema_name};"
    
    MYSQL_PWD='${params.db_rel.password}' mysql \
        --host=${params.db_rel.host} \
        --port=${params.db_rel.port} \
        --user=${params.db_rel.user} \
        ${params.db_schema_name} < ${params.release}/rfam_live_rel_${params.releasex}.sql

    """
}


workflow stage_rfam_live {
    take: 
        start    
    main:
        start \
        | mysql_dump \
        | restore_mysql \
        | set { done }
        
    emit: 
        done 
}

workflow {
    stage_rfam_live(Channel.of('start'))
}

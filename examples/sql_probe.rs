//! Query a MySQL server with vep_rs::sql: sql_probe HOST PORT USER DB QUERY
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let o = vep_rs::sql::MysqlOpts { host: a[1].clone(), port: a[2].parse().unwrap(), user: a[3].clone(), password: std::env::var("PW").unwrap_or_default(), db: Some(a[4].clone()).filter(|d| !d.is_empty()) };
    let db = vep_rs::sql::Mysql::open(&o).unwrap_or_else(|e| panic!("{e}"));
    use vep_rs::sql::Db;
    for r in db.query(&a[5], &[]).unwrap_or_else(|e| panic!("{e}")) {
        println!("{:?}", r);
    }
}

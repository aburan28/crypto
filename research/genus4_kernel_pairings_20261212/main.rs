mod classification;
#[cfg(test)]
mod controls;
mod elliptic;
mod field;
mod jacobian;
mod module;
mod poly;
mod records;

fn main() {
    classification::run();
    let map = records::check();
    if let Some(path) = std::env::args_os().nth(1) {
        use std::io::Write;
        std::fs::File::create_new(path)
            .unwrap()
            .write_all(map.as_bytes())
            .unwrap();
    }
}
